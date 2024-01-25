      SUBROUTINE STRIKE (SYM)
*     =================
      USE MSFLIB
      CHARACTER*1 SYM
      INTEGER*4   IDUMMY4

**      IF (SYM.EQ.'')  call beepqq (3000,500)
**      IDUMMY4 = messageboxqq("To continue?"C, ' 'C,
**     1          MB$OKCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONQUESTION)
**      IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
      RETURN
      END
