FUNCTION GETFILENAME(LPRG)
! Определение имени работающей программы и полного пути, откуда она вызвана
! FULLNAME - Полное имя с путем, откуда онп вызвана
!   PRGNAM - Короткое имя программы (без точки и расширения)
!     LPRG - Длина собственно имени программы без точки и расширения
!     LFSL - Длина полного пути, кончая последним слешем
   IMPLICIT NONE
   CHARACTER(LEN=:), ALLOCATABLE :: GETFILENAME
   INTEGER(4), INTENT(OUT) :: LPRG
   CHARACTER(500) :: FULLNAME
   INTEGER(4) :: I, LFSL
   LOGICAL(4) :: TRU
   I = 0
   TRU = .TRUE.
! FULLNAME - Имя программы с полным путем из командной строки
   FULLNAME = ''
   CALL GET_COMMAND_ARGUMENT(I, FULLNAME) ! Full path to program + PRGNAM
   LFSL = INDEX(FULLNAME,'/',TRU)
! Удалить .EXE, если оно есть в командной строке
   LFSL = INDEX(FULLNAME,'.',TRU)
   IF (LFSL < 0)  FULLNAME(LFSL:) = ' '
! LFSL - Длина полного пути к вызванной программе без ее имени, но включая слеш:
   LFSL = INDEX(FULLNAME,'/',TRU)
   LPRG = LEN_TRIM(FULLNAME)
! PRGNAM - Короткое имя программы
! LPRG   - Длина собственно имени программы  без точки и расширения:
   GETFILENAME = FULLNAME(LFSL+1:LPRG)
   LPRG = LFSL - LPRG
   RETURN
END FUNCTION GETFILENAME

FUNCTION GETPATHNAME(LFSL)
   IMPLICIT NONE
   CHARACTER(LEN=:), ALLOCATABLE :: GETPATHNAME
   INTEGER(4), INTENT(OUT) :: LFSL
   CHARACTER(500) :: FULLNAME
   INTEGER(4) :: I
   LOGICAL(4) :: TRU
   TRU = .TRUE.
   I = 0
   FULLNAME = ''
   CALL GET_COMMAND_ARGUMENT(I, FULLNAME)
   I = INDEX(FULLNAME, '/', TRU)
   GETPATHNAME = TRIM(ADJUSTL(FULLNAME(1:I)))
   LFSL = LEN_TRIM(GETPATHNAME)
   RETURN
END FUNCTION GETPATHNAME