      SUBROUTINE ERRMOMENT (CMOM,ERROR)
*     ====================
      USE MSFLIB
      Implicit none
      CHARACTER*21 CMOM
      LOGICAL*4    ERROR
      INTEGER*4    IDUMMY4
*                        123456789 123456789 123456789 123456
      CHARACTER*36 LINE/'                        To continue?'/

      LINE(1:21) = CMOM
**      IDUMMY4 = messageboxqq (LINE//' 'C,
**     1         'ERROR in Input moment:'C,
**     2          MB$OKCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONQUESTION)
**      IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ( )
*                                       --------
      ERROR = .TRUE.
      RETURN
      END
