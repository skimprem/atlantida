subroutine opewav (nw, &                        ! Число волн (out)
                   formatted_wave_filename, &   ! Форматированный файл волн
                   binary_wave_filename, &      ! Бинарный файл волн
                   exis14, &                    ! Существование файла да/нет
                   prwave, &                    !
                   iun4, &                      ! Номер файла форматированного файла (in)
                   iun14, &                     ! Номер бинарного файла (in)
                   lp)                          ! Номер файла для записи (in)
   implicit none
   integer(4), intent(out) :: nw, &             !
                              iun4, &           !
                              iun14, &          !
                              lp                !
   integer(4) :: l                              !
   integer(2) :: j                              !

   character(*), intent(in) :: formatted_wave_filename, binary_wave_filename 
   character(1) :: prwave
   character(len=:), allocatable :: act14, miss
   character(80) :: line
   logical(4) :: exis14, exis4

   act14='read'
   miss='File "Tide Potential Development" Missing'
   inquire(file = binary_wave_filename, exist = exis14)
   if(exis14 .eqv. .true.) then
      open(unit = iun14, file = binary_wave_filename, form = 'unformatted', status = 'old', action = 'read')
      read (iun14) line
      do  j = 1, 1000              ! re-writing comments till 'C****'
         read(iun14)  line
         if (prwave .eq. 'Y')  write (lp,"(a81)")  line
         if (line(:5) .eq. 'C****') exit
      end do
      read (iun14)  nw
   else
      inquire(file = formatted_wave_filename, exist = exis4)
      if(exis4 .eqv. .true.) then
         open(unit = iun4, file = formatted_wave_filename, status = 'old', action = 'read')
         l = index(formatted_wave_filename, '.')
         open(unit = iun14, file = formatted_wave_filename(1:l - 2)//'B'//formatted_wave_filename(l:), &
         form = 'unformatted', status = 'new', action = 'write')
         read (iun4, "(a80)") line
         write (iun14) line
         do  j = 1, 1000              ! re-writing comments till 'C****'
            read(iun4,'(a80)')  line
            write (iun14)  line
            if (prwave .eq. 'Y')  write (lp,"(a81)")  line
            if (line(:5) .eq. 'C****') exit
         end do
         read  (iun4,"(i5)") nw
         write (iun14) nw
      else
         print *, 'File '//formatted_wave_filename//' not found!'
         stop
      end if
   end if
   return
end subroutine