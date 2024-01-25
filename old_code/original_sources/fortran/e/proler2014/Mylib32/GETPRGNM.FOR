      SUBROUTINE GETPRGNAM (FULLNAME,PRGNAM,LPRG,LFSL)
*     ====================  <------> <---------------
* Определение имени работающей программы и полного пути, откуда она вызвана
* FULLNAME - Полное имя с путем, откуда онп вызвана
*   PRGNAM - Короткое имя программы (без точки и расширения) 
*     LPRG - Длина собственно имени программы без точки и расширения
*     LFSL - Длина полного пути, кончая последним слешем 

      Implicit none
      INTEGER*4     LPRG, LFSL !, IDUMMY4
      CHARACTER*260 FULLNAME
      CHARACTER*24  PRGNAM
      INTEGER*2     NS, k0/0/
      LOGICAL*4     TRU/.TRUE./

* FULLNAME - Имя программы с полным путем из командной строки
      FULLNAME = ' '
      call getarg (k0,FULLNAME,NS)        ! Full path to program + PRGNAM
*                        write (*,*)  'fullname=',fullname
      LFSL = index(FULLNAME,'\',TRU)
*     IF (LFSL.LE.0)  LFSL = 2            ! Программа взята из корня
* Удалить .EXE, если оно есть в командной строке
      LFSL = index(FULLNAME,'.',TRU)
      IF (LFSL.GT.0)  FULLNAME(LFSL:) = ' '

* LFSL - Длина полного пути к вызванной программе без ее имени, но включая слеш:
      LFSL = index(FULLNAME,'\',TRU)
      LPRG = len_trim(FULLNAME)
* PRGNAM - Короткое имя программы
* LPRG   - Длина собственно имени программы  без точки и расширения:
      PRGNAM = FULLNAME(LFSL+1:LPRG)
      LPRG = LFSL - LPRG
      RETURN
      END