program main

   use routines

   implicit none
   character(1000) :: arg
   character(1000) :: wave, ocean, seamer, messages
   character(1000) :: station
   character(1000) :: ini, grw_filename, common_files_path 
   character(1000), dimension(4) :: files
   character(1) :: ocnout
   integer(4), dimension(4) :: initim
   integer(4) :: year, month, day, unknown
   real(8) :: latitude, longitude, dlit, step
   real(4) :: height
   integer(4) :: i
   integer(1) :: code
   
   i = 0
   do while(i < command_argument_count())
      i = i + 1
      call get_command_argument(i, arg)
      select case(arg)
      case('--wave')
         i = i + 1
         call get_command_argument(i, arg)
         wave = trim(adjustl(arg)) 
      case('--ini')
         i = i + 1
         call get_command_argument(i, arg)
         ini = trim(adjustl(arg)) 
      case('--ocean')
         i = i + 1
         call get_command_argument(i, arg)
         ocean = trim(adjustl(arg)) 
      case('--seamer')
         i = i + 1
         call get_command_argument(i, arg)
         seamer = trim(adjustl(arg)) 
      case('--messages')
         i = i + 1
         call get_command_argument(i, arg)
         messages = trim(adjustl(arg)) 
      case('--station')
         i = i + 1
         call get_command_argument(i, arg)
         station = trim(adjustl(arg)) 
      case('--latitude')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) latitude
      case('--longitude')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) longitude
      case('--height')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) height
      case('--year')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) year
      case('--month')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) month
      case('--day')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) day
      case('--unknown')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) unknown
      case('--dlit')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) dlit
      case('--step')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) step
      case('--ocnout')
         i = i + 1
         call get_command_argument(i, arg)
         ocnout = trim(adjustl(arg))
      case('--code')
         i = i + 1
         call get_command_argument(i, arg)
         read(arg, *) code
      case('--grw')                          ! path to *.grw
         i = i + 1                           !
         call get_command_argument(i, arg)   !
         grw_filename = trim(adjustl(arg))   !
      case('--common')                       ! path to dir with files:
         i = i + 1                           ! Delta_T.dat
         call get_command_argument(i, arg)   ! WAVE-B.LST
         common_files_path = trim(adjustl(arg)) !
      end select
   end do

   files(1) = wave
   files(2) = ocean
   files(3) = seamer
   files(4) = messages
   initim(1) = year
   initim(2) = month
   initim(3) = day
   initim(4) = unknown

   call prolet(ini, files, station, latitude, longitude, height, initim, dlit, step, ocnout, code, grw_filename, common_files_path)

end program main
