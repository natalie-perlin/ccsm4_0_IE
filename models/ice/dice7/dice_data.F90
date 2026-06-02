!===============================================================================
! SVN: $Id: dice_data.F90 11582 2008-09-08 03:15:47Z mvertens $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dice7/trunk_tags/dice7_090907/dice_data.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dice_data -- holds "global" data
!
! !DESCRIPTION:
!    holds "global" data
!
! !REVISION HISTORY:
!    2007-Apr-20 - B. Kauffman, mods for parallel version, migrated from docn7
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module dice_data 

   use shr_sys_mod    ! shared system calls
   use shr_date_mod   ! shared date type and methods
   use shr_stream_mod ! shared date type and methods

   use dshr_kind      ! kinds for strong typing
   use dshr_domain    ! domain type and methods
   use dshr_bundle    ! bundle data
   use dshr_map       ! map data
   use dshr_nml       ! dshr namelist type & methods

   use dice_nml       ! dice namelist type & methods

   implicit none

   private ! except

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   ! none

! !PUBLIC DATA MEMBERS:

   public :: dice_data_comm     ! model's internal comm group
   public :: dice_data_commPID  ! this task's PID wrt comm
   public :: dice_data_commSize ! number of tasks in comm

   public :: dice_data_logUnit      ! log unit number
   public :: dice_data_logLevel     ! log level

   public :: dice_data_date         ! current model date 
   public :: dice_data_dshrNml      ! namelist input data, not-dice-specific
   public :: dice_data_diceNml      ! namelist input data, dice-specific

   public :: dice_data_fldNameMap_c2m ! map: model field names <- cpl API names
   public :: dice_data_fldNameMap_m2c ! map: model field names -> cpl API names

   public :: dice_data_domain       ! model's domain
   public :: dice_data_domainG      ! model's domain             [global]
   public :: dice_data_bunC2M       ! bundle: cpl     -> model
   public :: dice_data_bunS2M       ! bundle: streams -> model
   public :: dice_data_bunM2C       ! bundle: model   -> cpl  
   public :: dice_data_bunM2M       ! bundle: model   -> model (restart data)
   public :: dice_data_bunM2MG      ! bundle: model   -> model   [global]

   public :: dice_data_fieldsBunS2M ! list of stream->model fields
   public :: dice_data_fieldsBunC2M ! list of cpl   ->model fields
   public :: dice_data_fieldsBunM2C ! list of model ->cpl   fields
   public :: dice_data_fieldsBunM2M ! list of model ->model fields

   public :: dice_data_stream       ! input data stream     (for each stream)
   public :: dice_data_domRaw       ! raw data domain       (for each stream)
   public :: dice_data_bunRawLB     ! LB data, input domain (for each stream)
   public :: dice_data_bunRawUB     ! UB data, input domain (for each stream)
   public :: dice_data_bunLB        ! LB data, model domain (for each stream)
   public :: dice_data_bunUB        ! UB data, model domain (for each stream)

   public :: dice_data_mapfill      ! fill mapping
   public :: dice_data_mapscalar    ! scalar mapping
   public :: dice_data_mapvector    ! vector mapping
   public :: dice_data_doFill       ! flags map-fill
   public :: dice_data_doMap        ! flags map-regrid

   public :: dice_data_nuStream     ! stream number for u
   public :: dice_data_nvStream     ! stream number for v
   public :: dice_data_bunRawLBuv   ! uv LB on input domain
   public :: dice_data_bunRawUBuv   ! uv UB on input domain
   public :: dice_data_bunLBuv      ! uv LB on model domain
   public :: dice_data_bunUBuv      ! uv UB on model domain

!EOP

   !----------------------------------------------------------------------------
   ! intra-model communicator group
   !----------------------------------------------------------------------------
   integer(IN) :: dice_data_comm     ! model's internal MPI comm group
   integer(IN) :: dice_data_commPID  ! PID wrt comm
   integer(IN) :: dice_data_commSize ! number of tasks in comm

   !----------------------------------------------------------------------------
   ! Log file control
   !----------------------------------------------------------------------------
   integer(IN),save :: dice_data_logUnit  = 6  ! log unit number
   integer(IN),save :: dice_data_logLevel = 1  ! log level

   !----------------------------------------------------------------------------
   ! "model control flags" are used control model behaviour at run-time.
   ! This includes, for example, when to create restart files, when to stop,
   ! and run-time selection of physics options.
   ! 
   ! Control flags are set based on input from these runtime sources:
   ! 1) model date              (advances as model executes)
   ! 2) dshr namelist variables (user input)
   ! 2) dice namelist variables (user input)
   !----------------------------------------------------------------------------
   type(shr_date)                 ,target :: dice_data_date     ! model date 
   type(dshr_nml_nmlType)         ,target :: dice_data_dshrNml  ! dshr namelist vars
   type(dice_nml_nmlType)         ,target :: dice_data_diceNml  ! dice namelist vars

   !----------------------------------------------------------------------------
   ! maps that associate coupling API field names with model bundle field names
   !----------------------------------------------------------------------------

   character(16),parameter :: dice_data_fldNameMap_c2m(3,21) =    &
     reshape(                                                     &
     (/"So_t            ","to              ","required        " , &
       "So_s            ","s               ","required        " , &
       "So_u            ","uo              ","required        " , &
       "So_v            ","vo              ","required        " , &
       "So_dhdx         ","dhdx            ","required        " , &
       "So_dhdy         ","dhdy            ","required        " , &
       "Fioo_q          ","q               ","required        " , &
       "Sa_z            ","z               ","required        " , &
       "Sa_u            ","ua              ","required        " , &
       "Sa_v            ","va              ","required        " , &
       "Sa_ptem         ","ptem            ","required        " , &
       "Sa_tbot         ","tbot            ","required        " , &
       "Sa_shum         ","shum            ","required        " , &
       "Sa_dens         ","dens            ","required        " , &
       "Faxa_swndr      ","swndr           ","required        " , &
       "Faxa_swvdr      ","swvdr           ","required        " , &
       "Faxa_swndf      ","swndf           ","required        " , &
       "Faxa_swvdf      ","swvdf           ","required        " , &
       "Faxa_lwdn       ","lwdn            ","required        " , &
       "Faxa_rain       ","rain            ","required        " , &
       "Faxa_snow       ","snow            ","required        "/),&
     (/3,21/))

   character(16),parameter :: dice_data_fldNameMap_m2c(3,21) =    &
     reshape(                                                     &
     (/"Si_t            ","t               ","required        " , &
       "Si_tref         ","tref            ","required        " , &
       "Si_qref         ","qref            ","required        " , &
       "Si_ifrac        ","ifrac           ","required        " , &
       "Si_avsdr        ","avsdr           ","required        " , &
       "Si_anidr        ","anidr           ","required        " , &
       "Si_avsdf        ","avsdf           ","required        " , &
       "Si_anidf        ","anidf           ","required        " , &
       "Faii_taux       ","tauxa           ","required        " , &
       "Faii_tauy       ","tauya           ","required        " , &
       "Faii_lat        ","lat             ","required        " , &
       "Faii_sen        ","sen             ","required        " , &
       "Faii_lwup       ","lwup            ","required        " , &
       "Faii_evap       ","evap            ","required        " , &
       "Faii_swnet      ","swnet           ","required        " , &
       "Fioi_swpen      ","swpen           ","required        " , &
       "Fioi_melth      ","melth           ","required        " , &
       "Fioi_meltw      ","meltw           ","required        " , &
       "Fioi_salt       ","salt            ","required        " , &
       "Fioi_taux       ","tauxo           ","required        " , &
       "Fioi_tauy       ","tauyo           ","required        "/),&
     (/3,21/))

   !----------------------------------------------------------------------------
   ! end user bundles: field lists and data objects
   !----------------------------------------------------------------------------

   !--- all model->cpl fields ---
   character(*),parameter :: dice_data_fieldsBunM2C =        & 
   &   "t:tref:qref:ifrac:avsdr:anidr:avsdf:anidf:"       // &
   &   "tauxa:tauya:lat:sen:lwup:evap:swnet:"             // &
   &   "swpen:melth:meltw:salt:tauxo:tauyo"

   !--- all cpl->model fields ---
   character(*),parameter :: dice_data_fieldsBunC2M = & 
   &   "to:s:q:uo:vo:dhdx:dhdy:"                   // &
   &   "z:ua:va:ptem:tbot:shum:dens:"              // &
   &   "swndr:swvdr:swndf:swvdf:lwdn:rain:snow"

   !--- union of all fields in all streams (determined at run-time) ---
   character(CL)          :: dice_data_fieldsBunS2M

   !--- fields to be saved from previous time step (and on history file) ---
   character(CL)          :: dice_data_fieldsBunM2M

   type(dshr_domain_domainType),target :: dice_data_domain  ! model domain
   type(dshr_domain_domainType),target :: dice_data_domainG ! model domain [global]
   type(dshr_bundle_bundleType),target :: dice_data_bunM2C  ! m->c bundle
   type(dshr_bundle_bundleType),target :: dice_data_bunC2M  ! c->m bundle
   type(dshr_bundle_bundleType),target :: dice_data_bunS2M  ! s->m bundle
   type(dshr_bundle_bundleType),target :: dice_data_bunM2M  ! m->m bundle
   type(dshr_bundle_bundleType),target :: dice_data_bunM2MG ! m->m bundle  [global]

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
   type(shr_stream_streamType) ,pointer            :: dice_data_stream   (:) ! input streams
   type(dshr_domain_domainType),allocatable,target :: dice_data_domRaw   (:) ! input domains

   type(dshr_bundle_bundleType),allocatable,target :: dice_data_bunRawLB (:) ! LB on input domain
   type(dshr_bundle_bundleType),allocatable,target :: dice_data_bunRawUB (:) ! UB on input domain
   type(dshr_bundle_bundleType),allocatable,target :: dice_data_bunLB    (:) ! LB on model domain
   type(dshr_bundle_bundleType),allocatable,target :: dice_data_bunUB    (:) ! UB on model domain

   type(dshr_map_mapType)      ,allocatable,target :: dice_data_mapFill  (:) ! map: fill
   type(dshr_map_mapType)      ,allocatable,target :: dice_data_mapScalar(:) ! map: scalar
   type(dshr_map_mapType)      ,allocatable,target :: dice_data_mapVector(:) ! map: vector
   logical                     ,allocatable,target :: dice_data_doFill   (:) ! T => do data fill
   logical                     ,allocatable,target :: dice_data_doMap    (:) ! T => regrid data

   !----------------------------------------------------------------------------
   ! there is one of these for each requested vector map (allocated at run time):
   ! o index to streams containing the LB/UB (u,v) components of a vector field
   ! o temp LB & UB bundles containing both (u,v) components, unmapped
   ! o temp LB & UB bundles containing both (u,v) components, vector mapped
   !----------------------------------------------------------------------------
   integer(IN)                 ,allocatable        :: dice_data_nuStream  (:) ! stream number for u
   integer(IN)                 ,allocatable        :: dice_data_nvStream  (:) ! stream number for v
   type(dshr_bundle_bundleType),allocatable,target :: dice_data_bunRawLBuv(:) ! uv LB, unmapped
   type(dshr_bundle_bundleType),allocatable,target :: dice_data_bunRawUBuv(:) ! uv UB, unmapped
   type(dshr_bundle_bundleType),allocatable,target :: dice_data_bunLBuv   (:) ! uv LB, mapped
   type(dshr_bundle_bundleType),allocatable,target :: dice_data_bunUBuv   (:) ! uv UB, mapped

   save

!===============================================================================
!===============================================================================

end module dice_data

