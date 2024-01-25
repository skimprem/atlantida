      SUBROUTINE STOPREAD (DIAGN,FILNAM,NUMLIN)
*     ===================
* NUMLIN=0   '(first lines)'
* NUMLIN=-1  ' '
      Implicit none
      CHARACTER*5   DIAGN
      CHARACTER*(*) FILNAM
      INTEGER*4     NUMLIN,  L, L0/0/
      CHARACTER*106 LINE

**      CALL MUSVARAG ()
*          --------
      LINE = DIAGN//' at reading File '//FILNAM
*                5                  22   max. 22+48=70
      L = len_trim(LINE) + 1
      IF (NUMLIN.GT.0)  WRITE (LINE(L:),"('. Line',I9)")  NUMLIN
      IF (NUMLIN.EQ.0)  LINE(L:) = ' (first lines)'
      L = len_trim(LINE) + 12
      LINE(L:) = '.'
      LINE = trim(LINE)
**      CALL STOP666 (L,LINE(1:L),L0)
	
*          -------
      END
