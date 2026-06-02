 module pioglobal
  
#ifdef USEPIO
   use pio, only: iosystem_desc_t, IO_desc_t, Var_desc_t  ! _EXTERNAL
  
   implicit none
   private

 ! !PUBLIC DATA MEMBERS:

    type (iosystem_desc_t), public :: PIO_desc
!OLD    type (IO_desc_t), target, public :: IOdesc_r8,IOdesc_r4,IOdesc_i4
    type (IO_desc_t), public :: IOdesc_r8,IOdesc_r4,IOdesc_i4
#endif
 
 end module pioglobal
