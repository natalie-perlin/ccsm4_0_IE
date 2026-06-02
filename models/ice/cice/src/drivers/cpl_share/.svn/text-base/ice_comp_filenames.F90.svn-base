module ice_comp_filenames

  use ice_kinds_mod, only : char_len_long 

   implicit none

   public restart_filename           ! Filename generator for restarts

CONTAINS

   character(len=char_len_long) function restart_filename( yr_spec, mon_spec, day_spec, sec_spec )

     !! !DESCRIPTION: Create a filename from a filename specifyer. Interpret filename specifyer 
     !! string with: 
     !! %c for case, 
     !! %t for optional number argument sent into function
     !! %y for year
     !! %m for month
     !! %d for day
     !! %s for second
     !! %i for component instance index (nothing if only one instance; "." + index otherwise)
     !! %% for the "%" character
     !! If the filename specifyer has spaces " ", they will be trimmed out
     !! of the resulting filename.

     use ice_restart, only: runid

     use shr_sys_mod, only : shr_sys_abort

     use cice_multiinst_mod, only : inst_count, inst_index_string

     !! !INPUT/OUTPUT PARAMETERS:
     integer         , intent(in)  :: yr_spec         ! Simulation year
     integer         , intent(in)  :: mon_spec        ! Simulation month
     integer         , intent(in)  :: day_spec        ! Simulation day
     integer         , intent(in)  :: sec_spec        ! Seconds into current simulation day
    
     !! Local variables

     integer             :: i, n      ! Loop variables
     integer             :: year      ! Simulation year
     integer             :: month     ! Simulation month
     integer             :: day       ! Simulation day
     integer             :: ncsec     ! Seconds into current simulation day
     character(len=char_len_long) :: string    ! Temporary character string 
     character(len=char_len_long) :: format    ! Format character string 
     character(len=char_len_long) :: filename_spec = '%c.cice%i.r.%y-%m-%d-%s' ! ice restarts

     !-----------------------------------------------------------------
     ! Determine year, month, day and sec to put in filename
     !-----------------------------------------------------------------

     if ( len_trim(filename_spec) == 0 )then
        call shr_sys_abort ('restart_filename: filename specifier is empty')
     end if

     if ( index(trim(filename_spec)," ") /= 0 )then
        call shr_sys_abort ('restart_filename: filename specifier can not contain a space:' &
                            //trim(filename_spec))
     end if

     year  = yr_spec
     month = mon_spec
     day   = day_spec
     ncsec = sec_spec

     !! Go through each character in the filename specifyer and interpret if special string

     i = 1
     restart_filename = ''

     do while ( i <= len_trim(filename_spec) )
        if ( filename_spec(i:i) == "%" )then
           i = i + 1
           select case( filename_spec(i:i) )
              case( 'c' )   ! runid
                 string = trim(runid)
              case ( 'i' )  ! instance index
                 !! Make sure cice_multiinst_mod has been initialized before using!!
                 
                 if (inst_count == 1) then
                    string = ""
                 else
                    string = "." // trim(inst_index_string)
                 end if
              case( 'y' )   ! year
                 if ( year > 99999   ) then
                    format = '(i6.6)'
                 else if ( year > 9999    ) then
                    format = '(i5.5)'
                 else
                    format = '(i4.4)'
                 end if
                
                 write(string,format) year
              case( 'm' )   ! month
                 write(string,'(i2.2)') month
              case( 'd' )   ! day
                 write(string,'(i2.2)') day
              case( 's' )   ! second
                 write(string,'(i5.5)') ncsec
              case( '%' )   ! percent character
                 string = "%"
              case default
                 call shr_sys_abort ('restart_filename: Invalid expansion character: ' &
                                     // filename_spec(i:i))
           end select
        else
           n = index( filename_spec(i:), "%" )
           if ( n == 0 ) n = len_trim( filename_spec(i:) ) + 1
           if ( n == 0 ) exit 
           string = filename_spec(i:n+i-2)
           i = n + i - 2
        end if

        if ( len_trim(restart_filename) == 0 )then
           restart_filename = trim(string)
        else
           if ((len_trim(restart_filename)+len_trim(string)) >= char_len_long) then
              call shr_sys_abort ('restart_filename Resultant filename too long')
           end if

           restart_filename = trim(restart_filename) // trim(string)
        end if
        i = i + 1
     end do

     if ( len_trim(restart_filename) == 0 )then
        call shr_sys_abort ('restart_filename: Resulting filename is empty')
     end if

   end function restart_filename

end module ice_comp_filenames
