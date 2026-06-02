!===============================================================================
! SVN $Id: datm_data.F90 15861 2009-05-02 21:46:28Z mvertens $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_data.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_data -- holds "global" data
!
! !DESCRIPTION:
!    holds "global" data
!
! !REVISION HISTORY:
!    2008-Oct-02 - E. Kluzek, add time interpolation alogrithm string name
!    2005-Nov-21 - B. Kauffman, first version, adapted from datm7 code
!
! !INTERFACE: ------------------------------------------------------------------

module datm_data 

   use shr_sys_mod    ! shared system calls
   use shr_date_mod   ! shared date type and methods
   use shr_stream_mod ! shared date type and methods

   use dshr_kind      ! kinds for strong typing
   use dshr_domain    ! domain type and methods
   use dshr_bundle    ! bundle data
   use dshr_map       ! map data
   use dshr_nml       ! dshr namelist type & methods

   use datm_nml       ! datm namelist type & methods

   implicit none

   private ! except

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   ! none

! !PUBLIC DATA MEMBERS:

   public :: datm_data_comm         ! model's internal comm group
   public :: datm_data_commPID      ! this task's PID wrt comm
   public :: datm_data_commSize     ! number of tasks in comm

   public :: datm_data_logUnit      ! log unit number
   public :: datm_data_logLevel     ! log level

   public :: datm_data_date         ! current model date 
   public :: datm_data_dshrNml      ! namelist input data, not-datm-specific
   public :: datm_data_datmNml      ! namelist input data, datm-specific

   public :: datm_data_domain       ! model's domain
   public :: datm_data_domainG      ! model's domain             [global]
   public :: datm_data_bunC2M       ! bundle: cpl     -> model
   public :: datm_data_bunS2M       ! bundle: streams -> model
   public :: datm_data_bunM2C       ! bundle: model   -> cpl  
   public :: datm_data_bunM2M       ! bundle: model   -> model (restart data)
   public :: datm_data_bunM2MG      ! bundle: model   -> model   [global]

   public :: datm_data_fieldsBunS2M ! list of stream->model fields
   public :: datm_data_fieldsBunC2M ! list of cpl   ->model fields
   public :: datm_data_fieldsBunM2C ! list of model ->cpl   fields
   public :: datm_data_fieldsBunM2M ! list of model ->model fields

   public :: datm_data_stream       ! input data stream     (for each stream)
   public :: datm_data_domRaw       ! raw data domain       (for each stream)
   public :: datm_data_bunRawLB     ! LB data, input domain (for each stream)
   public :: datm_data_bunRawUB     ! UB data, input domain (for each stream)
   public :: datm_data_bunLB        ! LB data, model domain (for each stream)
   public :: datm_data_bunUB        ! UB data, model domain (for each stream)

   public :: datm_data_mapfill      ! fill mapping
   public :: datm_data_mapscalar    ! scalar mapping
   public :: datm_data_mapvector    ! vector mapping
   public :: datm_data_doFill       ! flags map-fill
   public :: datm_data_doMap        ! flags map-regrid
   public :: datm_data_tInterpAlgo  ! time interpolation alogrithm

   public :: datm_data_nuStream     ! stream number for u
   public :: datm_data_nvStream     ! stream number for v
   public :: datm_data_bunRawLBuv   ! uv LB on input domain
   public :: datm_data_bunRawUBuv   ! uv UB on input domain
   public :: datm_data_bunLBuv      ! uv LB on model domain
   public :: datm_data_bunUBuv      ! uv UB on model domain

!EOP

   !----------------------------------------------------------------------------
   ! intra-model communicator group
   !----------------------------------------------------------------------------
   integer(IN) :: datm_data_comm     ! model's internal MPI comm group
   integer(IN) :: datm_data_commPID  ! PID wrt comm
   integer(IN) :: datm_data_commSize ! number of tasks in comm

   !----------------------------------------------------------------------------
   ! Log file control
   !----------------------------------------------------------------------------
   integer(IN)      :: datm_data_logUnit  = 6  ! log unit number
   integer(IN)      :: datm_data_logLevel = 1  ! log level

   !----------------------------------------------------------------------------
   ! "model control flags" are used control model behaviour at run-time.
   ! This includes, for example, when to create restart files, when to stop,
   ! and run-time selection of physics options.
   ! 
   ! Control flags are set based on input from these runtime sources:
   ! 1) model date              (advances as model executes)
   ! 2) dshr namelist variables (user input)
   ! 2) datm namelist variables (user input)
   !----------------------------------------------------------------------------
   type(shr_date)                 ,target :: datm_data_date     ! model date 
   type(dshr_nml_nmlType)         ,target :: datm_data_dshrNml  ! dshr namelist vars
   type(datm_nml_nmlType)         ,target :: datm_data_datmNml  ! datm namelist vars

   !---special constant for aerosols --- 
   real(R8), public :: datm_const_aerodep = 1.e29_r8
	
   !--- all model->cpl fields ---
   character(*),parameter :: datm_data_fieldsBunM2C =                             & 
   &  'z:u:v:tbot:ptem:shum:dens:pbot:pslv'                                    // &
   &  ':lwdn:rainc:rainl:snowc:snowl:swndr:swvdr:swndf:swvdf:swnet'            // &
   &  ':co2prog:co2diag:bcphidry:bcphodry:bcphiwet:ocphidry:ocphodry:ocphiwet' // &
   &  ':dstwet1:dstwet2:dstwet3:dstwet4:dstdry1:dstdry2:dstdry3:dstdry4'

   !--- all cpl->model fields ---
   character(*),parameter :: datm_data_fieldsBunC2M =                      & 
   &  'tref:qref:avsdr:anidr:avsdf:anidf:ts:to:snowh:lfrac:ifrac:ofrac' // &
   &  ':taux:tauy:lat:sen:lwup:evap'                                    // &
   &  ':co2lnd:co2ocn:dms'

   !--- union of all fields in all streams (determined at run-time) ---
   character(CL)          :: datm_data_fieldsBunS2M

   !--- fields to be saved from previous time step (and on history file) ---
   character(CL)          :: datm_data_fieldsBunM2M

   type(dshr_domain_domainType),target :: datm_data_domain  ! model domain
   type(dshr_domain_domainType),target :: datm_data_domainG ! model domain [global]
   type(dshr_bundle_bundleType),target :: datm_data_bunM2C  ! m->c bundle
   type(dshr_bundle_bundleType),target :: datm_data_bunC2M  ! c->m bundle
   type(dshr_bundle_bundleType),target :: datm_data_bunS2M  ! s->m bundle
   type(dshr_bundle_bundleType),target :: datm_data_bunM2M  ! m->m bundle
   type(dshr_bundle_bundleType),target :: datm_data_bunM2MG ! m->m bundle  [global]

   !----------------------------------------------------------------------------
   ! there is one of these for each input stream (allocated at run time):
   ! o input stream data type
   ! o raw data domains (domains of input data streams)
   ! o LB & UB bundles on raw data domain
   ! o LB & UB bundles on model data domain
   ! o map data type for filling raw data
   ! o map data type for scalar mapping
   ! o map data type for vector mapping
   ! o logical flags that indicate mapping or filling is needed
   !----------------------------------------------------------------------------
   type(shr_stream_streamType) ,pointer            :: datm_data_stream   (:)  ! input streams
   type(dshr_domain_domainType),allocatable,target :: datm_data_domRaw   (:)  ! input domains

   type(dshr_bundle_bundleType),allocatable,target :: datm_data_bunRawLB (:)  ! LB on input domain
   type(dshr_bundle_bundleType),allocatable,target :: datm_data_bunRawUB (:)  ! UB on input domain
   type(dshr_bundle_bundleType),allocatable,target :: datm_data_bunLB    (:)  ! LB on model domain
   type(dshr_bundle_bundleType),allocatable,target :: datm_data_bunUB    (:)  ! UB on model domain

   type(dshr_map_mapType)      ,allocatable,target :: datm_data_mapFill  (:)  ! map: fill
   type(dshr_map_mapType)      ,allocatable,target :: datm_data_mapScalar(:)  ! map: scalar
   type(dshr_map_mapType)      ,allocatable,target :: datm_data_mapVector(:)  ! map: vector
   logical                     ,allocatable,target :: datm_data_doFill   (:)  ! T => do data fill
   logical                     ,allocatable,target :: datm_data_doMap    (:)  ! T => regrid data
   character(CS)               ,pointer            :: datm_data_tInterpAlgo(:)! time interpolation alogrithm

   !----------------------------------------------------------------------------
   ! there is one of these for each requested vector map (allocated at run time):
   ! o index to streams containing the LB/UB (u,v) components of a vector field
   ! o temp LB & UB bundles containing both (u,v) components, unmapped
   ! o temp LB & UB bundles containing both (u,v) components, vector mapped
   !----------------------------------------------------------------------------
   integer(IN)                 ,allocatable        :: datm_data_nuStream  (:) ! stream number for u
   integer(IN)                 ,allocatable        :: datm_data_nvStream  (:) ! stream number for v
   type(dshr_bundle_bundleType),allocatable,target :: datm_data_bunRawLBuv(:) ! uv LB, unmapped
   type(dshr_bundle_bundleType),allocatable,target :: datm_data_bunRawUBuv(:) ! uv UB, unmapped
   type(dshr_bundle_bundleType),allocatable,target :: datm_data_bunLBuv   (:) ! uv LB, mapped
   type(dshr_bundle_bundleType),allocatable,target :: datm_data_bunUBuv   (:) ! uv UB, mapped

   save

!===============================================================================
!===============================================================================

end module datm_data

