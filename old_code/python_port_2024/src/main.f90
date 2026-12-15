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
      case('--name')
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

   ! files(1) = wave
   ! files(2) = ocean
   ! files(3) = seamer
   ! files(4) = messages
   files = (/wave, ocean, seamer, messages/)
   initim = (/year, month, day, unknown/)
   ! initim(1) = year
   ! initim(2) = month
   ! initim(3) = day
   ! initim(4) = unknown

   print '(a, 1xa)', 'ini:', trim(ini)
   print '(a, 4(1xa))', 'files:', trim(files(1)), trim(files(2)), trim(files(3)), trim(files(4))
   print '(a, 1xa)', 'station:', trim(station)
   print '(a, 1xf7.4)', 'latitude:', latitude
   print '(a, 1xf7.4)', 'longitude:', longitude
   print '(a, 1xf5.1)', 'height:', height
   print '(a, 4(1xi4))', 'initim:', initim(1), initim(2), initim(3), initim(4)
   print '(a, 1xf3.1)', 'dlit:', dlit
   print '(a, 1xf3.1)', 'step:', step
   print '(a, 1xa)', 'ocnout:', ocnout
   print '(a, 1xi1)', 'code:', code
   print '(a, 1xa)', 'grw_filename:', trim(grw_filename)
   print '(a, 1xa)', 'common_files_path:', trim(common_files_path)

   call prolet(&
      ini, &
      files, &
      station, &
      latitude, &
      longitude, &
      height, &
      initim, &
      dlit, &
      step, &
      ocnout, &
      code, &
      grw_filename, &
      common_files_path &
   )

end program main
