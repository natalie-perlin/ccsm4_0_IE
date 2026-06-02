!===============================================================================
! SVN: $Id: docn_data.F90 16817 2009-06-25 23:06:36Z kauff $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/docn_data.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: docn_data -- holds "global" data
!
! !DESCRIPTION:
!    holds "global" data
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module docn_data 

   use shr_sys_mod    ! shared system calls
   use shr_date_mod   ! shared date type and methods
   use shr_stream_mod ! shared date type and methods

   use dshr_kind      ! kinds for strong typing
   use dshr_domain    ! domain type and methods
   use dshr_bundle    ! bundle data
   use dshr_map       ! map data
   use dshr_nml       ! dshr namelist type & methods

   use docn_nml       ! docn namelist type & methods

   implicit none

   private ! except

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   ! none

! !PUBLIC DATA MEMBERS:

   public :: docn_data_comm         ! model's internal comm group
   public :: docn_data_commPID      ! this task's PID wrt comm
   public :: docn_data_commSize     ! number of tasks in comm

   public :: docn_data_logUnit      ! log unit number
   public :: docn_data_logLevel     ! log level

   public :: docn_data_date         ! current model date 
   public :: docn_data_dshrNml      ! namelist input data, not-docn-specific
   public :: docn_data_docnNml      ! namelist input data, docn-specific

   public :: docn_data_fldNameMap_c2m ! map: model field names <- cpl API names
   public :: docn_data_fldNameMap_m2c ! map: model field names -> cpl API names

   public :: docn_data_domain       ! model's domain
   public :: docn_data_domainG      ! model's domain             [global]
   public :: docn_data_bunC2M       ! bundle: cpl     -> model
   public :: docn_data_bunS2M       ! bundle: streams -> model
   public :: docn_data_bunM2C       ! bundle: model   -> cpl  
   public :: docn_data_bunM2M       ! bundle: model   -> model (restart data)
   public :: docn_data_bunM2MG      ! bundle: model   -> model   [global]

   public :: docn_data_fieldsBunS2M ! list of stream->model fields
   public :: docn_data_fieldsBunC2M ! list of cpl   ->model fields
   public :: docn_data_fieldsBunM2C ! list of model ->cpl   fields
   public :: docn_data_fieldsBunM2M ! list of model ->model fields

   public :: docn_data_stream       ! input data stream     (for each stream)
   public :: docn_data_domRaw       ! raw data domain       (for each stream)
   public :: docn_data_bunRawLB     ! LB data, input domain (for each stream)
   public :: docn_data_bunRawUB     ! UB data, input domain (for each stream)
   public :: docn_data_bunLB        ! LB data, model domain (for each stream)
   public :: docn_data_bunUB        ! UB data, model domain (for each stream)

   public :: docn_data_mapfill      ! fill mapping
   public :: docn_data_mapscalar    ! scalar mapping
   public :: docn_data_mapvector    ! vector mapping
   public :: docn_data_doFill       ! flags map-fill
   public :: docn_data_doMap        ! flags map-regrid

   public :: docn_data_nuStream     ! stream number for u
   public :: docn_data_nvStream     ! stream number for v
   public :: docn_data_bunRawLBuv   ! uv LB on input domain
   public :: docn_data_bunRawUBuv   ! uv UB on input domain
   public :: docn_data_bunLBuv      ! uv LB on model domain
   public :: docn_data_bunUBuv      ! uv UB on model domain

!EOP

   !----------------------------------------------------------------------------
   ! intra-model communicator group
   !----------------------------------------------------------------------------
   integer(IN),save :: docn_data_comm     ! model's internal MPI comm group
   integer(IN),save :: docn_data_commPID  ! PID wrt comm
   integer(IN),save :: docn_data_commSize ! number of tasks in comm

   !----------------------------------------------------------------------------
   ! Log file control
   !----------------------------------------------------------------------------
   integer(IN),save :: docn_data_logUnit  = 6  ! log unit number
   integer(IN),save :: docn_data_logLevel = 1  ! log level

   !----------------------------------------------------------------------------
   ! "model control flags" are used control model behaviour at run-time.
   ! This includes, for example, when to create restart files, when to stop,
   ! and run-time selection of physics options.
   ! 
   ! Control flags are set based on input from these runtime sources:
   ! 1) model date              (advances as model executes)
   ! 2) dshr namelist variables (user input)
   ! 2) docn namelist variables (user input)
   !----------------------------------------------------------------------------
   type(shr_date)                 ,target,save :: docn_data_date     ! model date 
   type(dshr_nml_nmlType)         ,target,save :: docn_data_dshrNml  ! dshr namelist vars
   type(docn_nml_nmlType)         ,target,save :: docn_data_docnNml  ! docn namelist vars

   !----------------------------------------------------------------------------
   ! maps that associate coupling API field names with model bundle field names
   !----------------------------------------------------------------------------

   character(16),parameter :: docn_data_fldNameMap_c2m(3,19) =   &
     reshape(                                                    &
     (/"Si_ifrac        ","ifrac           ","required        ", &
       "Sa_pslv         ","pslv            ","required        ", &
       "Sx_duu10n       ","duu10n          ","required        ", &
       "Foxx_taux       ","taux            ","required        ", &
       "Foxx_tauy       ","tauy            ","required        ", &
       "Foxx_swnet      ","swnet           ","required        ", &
       "Foxx_lat        ","lat             ","required        ", &
       "Foxx_sen        ","sen             ","required        ", &
       "Foxx_lwup       ","lwup            ","required        ", &
       "Foxx_lwdn       ","lwdn            ","required        ", &
       "Foxx_melth      ","melth           ","required        ", &
       "Foxx_salt       ","salt            ","required        ", &
       "Foxx_prec       ","prec            ","required        ", &
       "Foxx_snow       ","snow            ","required        ", &
       "Foxx_rain       ","rain            ","required        ", &
       "Foxx_evap       ","evap            ","required        ", &
       "Foxx_meltw      ","meltw           ","required        ", &
       "Forr_roff       ","roff            ","required        ", &
       "Forr_ioff       ","ioff            ","required        "/),&
     (/3,19/))

   character(16),parameter :: docn_data_fldNameMap_m2c(3,7) =     &
     reshape(                                                     &
     (/"So_t            ","t               ","required        " , &
       "So_u            ","u               ","required        " , &
       "So_v            ","v               ","required        " , &
       "So_s            ","s               ","required        " , &
       "So_dhdx         ","dhdx            ","required        " , &
       "So_dhdy         ","dhdy            ","required        " , &
       "Fioo_q          ","q               ","required        "/),&
     (/3,7/))

   !----------------------------------------------------------------------------
   ! end user bundles: field lists and data objects
   !----------------------------------------------------------------------------

   !--- all model->cpl fields ---
   character(*),parameter :: docn_data_fieldsBunM2C = & 
   &   "t:u:v:s:dhdx:dhdy:q"

   !--- all cpl->model fields ---
   character(*),parameter :: docn_data_fieldsBunC2M = & 
   &   "ifrac:pslv:duu10n:taux:tauy:swnet:lat:sen:lwup:lwdn"   //  &
   &   ":melth:salt:prec:snow:rain:evap:meltw:roff:ioff"

   !--- union of all fields in all streams (determined at run-time) ---
   character(CL),save     :: docn_data_fieldsBunS2M

   !--- fields to be saved from previous time step (and on history file) ---
   character(CL),save     :: docn_data_fieldsBunM2M

   type(dshr_domain_domainType),target,save :: docn_data_domain  ! model domain
   type(dshr_domain_domainType),target,save :: docn_data_domainG ! model domain [global]
   type(dshr_bundle_bundleType),target,save :: docn_data_bunM2C  ! m->c bundle
   type(dshr_bundle_bundleType),target,save :: docn_data_bunC2M  ! c->m bundle
   type(dshr_bundle_bundleType),target,save :: docn_data_bunS2M  ! s->m bundle
   type(dshr_bundle_bundleType),target,save :: docn_data_bunM2M  ! m->m bundle
   type(dshr_bundle_bundleType),target,save :: docn_data_bunM2MG ! m->m bundle  [global]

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
   type(shr_stream_streamType) ,pointer           ,save :: docn_data_stream   (:) ! input streams
   type(dshr_domain_domainType),allocatable,target,save :: docn_data_domRaw   (:) ! input domains

   type(dshr_bundle_bundleType),allocatable,target,save :: docn_data_bunRawLB (:) ! LB on input domain
   type(dshr_bundle_bundleType),allocatable,target,save :: docn_data_bunRawUB (:) ! UB on input domain
   type(dshr_bundle_bundleType),allocatable,target,save :: docn_data_bunLB    (:) ! LB on model domain
   type(dshr_bundle_bundleType),allocatable,target,save :: docn_data_bunUB    (:) ! UB on model domain

   type(dshr_map_mapType)      ,allocatable,target,save :: docn_data_mapFill  (:) ! map: fill
   type(dshr_map_mapType)      ,allocatable,target,save :: docn_data_mapScalar(:) ! map: scalar
   type(dshr_map_mapType)      ,allocatable,target,save :: docn_data_mapVector(:) ! map: vector
   logical                     ,allocatable,target,save :: docn_data_doFill   (:) ! T => do data fill
   logical                     ,allocatable,target,save :: docn_data_doMap    (:) ! T => regrid data

   !----------------------------------------------------------------------------
   ! there is one of these for each requested vector map (allocated at run time):
   ! o index to streams containing the LB/UB (u,v) components of a vector field
   ! o temp LB & UB bundles containing both (u,v) components, unmapped
   ! o temp LB & UB bundles containing both (u,v) components, vector mapped
   !----------------------------------------------------------------------------
   integer(IN)                 ,allocatable       ,save :: docn_data_nuStream  (:) ! stream number for u
   integer(IN)                 ,allocatable       ,save :: docn_data_nvStream  (:) ! stream number for v
   type(dshr_bundle_bundleType),allocatable,target,save :: docn_data_bunRawLBuv(:) ! uv LB, unmapped
   type(dshr_bundle_bundleType),allocatable,target,save :: docn_data_bunRawUBuv(:) ! uv UB, unmapped
   type(dshr_bundle_bundleType),allocatable,target,save :: docn_data_bunLBuv   (:) ! uv LB, mapped
   type(dshr_bundle_bundleType),allocatable,target,save :: docn_data_bunUBuv   (:) ! uv UB, mapped

!===============================================================================
!===============================================================================

end module docn_data

