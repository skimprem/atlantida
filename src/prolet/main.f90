! Command line program PROLET (same options as the original):
!   prolet --name STATION --latitude DEG --longitude DEG --height M
!          --year Y --month M --day D --dlit DAYS --step MINUTES
!          --ocnout Y|N --code KOD --grw PROLET.GRW --common DATA/common/
!          [--wave NAME] [--unknown HOUR]
! Writes RESULTS.DAT and RESULTS.PRN to the current directory.
! --wave: the GRW name written to the protocol RESULTS.PRN.
! --ini, --ocean, --seamer, --messages are accepted for compatibility with
! old scripts and ignored (the original used them for PROLET.INI and for
! output files it never wrote).
program main
   use routines
   implicit none
   character(1000) :: arg, opt
   character(1000) :: wave = 'PROLET.GRW', ocean = 'none', seamer = 'none', messages = 'none'
   character(1000) :: station = 'station', ini = 'filini.ini'
   character(1000) :: grw_filename = 'PROLET.GRW', common_files_path = ' '
   character(1000), dimension(4) :: files
   character(1) :: ocnout = 'Y'
   integer(4), dimension(4) :: initim
   integer(4) :: year = 2000, month = 1, day = 1, unknown = 0
   real(8) :: latitude = 0.d0, longitude = 0.d0, dlit = 1.d0, step = 60.d0
   real(4) :: height = 0.
   integer(4) :: i, ios, err
   character(512) :: message
   integer(1) :: code = 0

   i = 0
   do while (i < command_argument_count())
      i = i + 1
      call get_command_argument(i, opt)
      if (opt == '-h' .or. opt == '--help') then
         call usage()
         stop
      end if
      i = i + 1
      if (i > command_argument_count()) call fail('missing value of '//trim(opt))
      call get_command_argument(i, arg)
      arg = adjustl(arg)
      ios = 0
      select case (opt)
      case ('--wave');      wave = arg
      case ('--ini');       ini = arg
      case ('--ocean');     ocean = arg
      case ('--seamer');    seamer = arg
      case ('--messages');  messages = arg
      case ('--name');      station = arg
      case ('--latitude');  read (arg, *, iostat=ios) latitude
      case ('--longitude'); read (arg, *, iostat=ios) longitude
      case ('--height');    read (arg, *, iostat=ios) height
      case ('--year');      read (arg, *, iostat=ios) year
      case ('--month');     read (arg, *, iostat=ios) month
      case ('--day');       read (arg, *, iostat=ios) day
      case ('--unknown');   read (arg, *, iostat=ios) unknown
      case ('--dlit');      read (arg, *, iostat=ios) dlit
      case ('--step');      read (arg, *, iostat=ios) step
      case ('--ocnout');    ocnout = arg(1:1)
      case ('--code');      read (arg, *, iostat=ios) code
      case ('--grw');       grw_filename = arg
      case ('--common');    common_files_path = arg   ! Delta_T.dat, WAVE-B.LST
      case default
         call fail('unknown option '//trim(opt))
      end select
      if (ios /= 0) call fail('invalid value of '//trim(opt)//': '//trim(arg))
   end do

   files = [wave, ocean, seamer, messages]
   initim = [year, month, day, unknown]

   print '(a, 1x, a)', 'wave:', trim(wave)
   print '(a, 1x, a)', 'station:', trim(station)
   print '(a, 1x, f9.4)', 'latitude:', latitude
   print '(a, 1x, f9.4)', 'longitude:', longitude
   print '(a, 1x, f7.1)', 'height:', height
   print '(a, 4(1x, i4))', 'initim:', initim
   print '(a, 1x, f9.3)', 'dlit:', dlit
   print '(a, 1x, f9.3)', 'step:', step
   print '(a, 1x, a)', 'ocnout:', ocnout
   print '(a, 1x, i1)', 'code:', code
   print '(a, 1x, a)', 'grw_filename:', trim(grw_filename)
   print '(a, 1x, a)', 'common_files_path:', trim(common_files_path)

   call prolet(ini, files, station, latitude, longitude, height, initim, dlit, step, &
               ocnout, code, grw_filename, common_files_path)
   call last_error(err, message)
   if (err /= 0) then
      write (0, '(a)') 'prolet: '//trim(message)
      stop 1, quiet=.true.
   end if

contains

   subroutine usage()
      print '(a)', 'usage: prolet --name STATION --latitude DEG --longitude DEG --height M', &
         '              --year Y --month M --day D --dlit DAYS --step MINUTES', &
         '              --ocnout Y|N --code KOD --grw PROLET.GRW --common DIR/', &
         '              [--wave NAME] [--unknown HOUR]', &
         '--ini, --ocean, --seamer, --messages: accepted and ignored.', &
         'KOD: 0 gravity, 2 vertical, 3 SN, 4 EW displacement, 5 SN, 6 EW tilt,', &
         '     7, 8, 9 strain.  Writes RESULTS.DAT and RESULTS.PRN.'
   end subroutine

   subroutine fail(text)
      character(*), intent(in) :: text
      write (0, '(a)') 'prolet: '//trim(text)
      stop 2, quiet=.true.
   end subroutine

end program main
