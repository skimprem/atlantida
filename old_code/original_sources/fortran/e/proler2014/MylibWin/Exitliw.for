      LOGICAL*4 FUNCTION EXITLI ()
*               ===============
      USE MSFLIB
      Implicit none
      INTEGER*4   IDUMMY4

      EXITLI =.TRUE.
	
**      IDUMMY4 = messageboxqq
**     1        ('Begin computation?   ( "No" = Repeat settings)'C,
**     2         'End of Parameters Setting'C,
**     3          MB$YESNOCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONQUESTION)
**	IDUMMY4=MB$IDYES
**      IF (IDUMMY4.EQ.MB$IDYES)  EXITLI = .TRUE.
**	IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
*                                       --------
      RETURN
      END
