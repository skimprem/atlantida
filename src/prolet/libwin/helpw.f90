SUBROUTINE HELP (NAMEIN, JHELP)
   IMPLICIT NONE
   INTERFACE
      FUNCTION GETFILENAME(LPRG)
         CHARACTER(LEN=:), ALLOCATABLE :: GETFILENAME
         INTEGER(4), INTENT(OUT) :: LPRG
      END FUNCTION GETFILENAME
      FUNCTION GETPATHNAME(LFSL)
         CHARACTER(LEN=:), ALLOCATABLE:: GETPATHNAME
         INTEGER(4), INTENT(OUT) :: LFSL
      END FUNCTION GETPATHNAME
   END INTERFACE
   INTEGER(4), INTENT(INOUT) :: JHELP
   INTEGER(4) :: LFP, LPG
   CHARACTER(LEN=:), ALLOCATABLE :: PRGNAM, EXT, HLPTAIL, HLPNAM
   CHARACTER(*), INTENT(INOUT) :: NAMEIN
   CHARACTER(260) :: FULLNAME
   LOGICAL(4) :: TRU, EXIS
   TRU = .TRUE.
   IF (JHELP.LT.0) THEN
      LFP    = INDEX(NAMEIN,'.',TRU)   ! Backward
      EXT    = NAMEIN(LFP+1:)
      NAMEIN = NAMEIN(1:LFP-1)
   END IF
   HLPTAIL = '.'    ! if (JHELP=0)
   IF (JHELP > 0)  WRITE (HLPTAIL, "('-',I2.2,'.')")  JHELP
   PRGNAM = GETFILENAME(LPG)
   FULLNAME = GETPATHNAME(LFP)
   HLPNAM = NAMEIN
   ! IF (HLPNAM == ' ')  HLPNAM = PRGNAM
   ! IF (NAMEIN(1:1) == '&') THEN
   !    NAMEIN = NAMEIN(2:)
   !    PRGNAM = NAMEIN
   !    HLPNAM = NAMEIN
   ! END IF
   ! FULLNAME(LFP+1:) = PRGNAM
! PRGNAM - Короткое имя программы (в т. ч. после замены PRGNAM на NAMEIN без &)
! LPG - Длина собственно имени программы (или ее заменителя NAMEIN(2:)) без точки и расширения:
   LPG    = LEN_TRIM(FULLNAME) - LFP
   HLPNAM = TRIM(HLPNAM)//HLPTAIL
   FULLNAME(LFP+1:) = TRIM(HLPNAM)//EXT
   INQUIRE (FILE=FULLNAME,EXIST=EXIS)
   IF (EXIS) THEN
! Если файл найден, то
!     JHELP=0 или JHELP>0 ... выдать его на экран
!     JHELP<0             ... открыть его
      IF (JHELP > 0) THEN
         PRINT *, TRIM(FULLNAME)//' is not opened.'//' Communicate to Ernst Boyarsky please'
      ELSE
         LFP = -JHELP
         REWIND(LFP) ! Без этого в какой-то момент открывается уже открытый файл
                     ! и цикл считывания становится бесконечным
         OPEN (UNIT=LFP, FILE=TRIM(FULLNAME), ACTION='READ', STATUS = 'OLD')
         JHELP = 0
         NAMEIN = trim(HLPNAM)//EXT
      END IF
   ELSE
      LFP = INDEX(FULLNAME,'.',TRU)
      PRINT *, TRIM(FULLNAME)//' are not found.'
   END IF
   RETURN
END