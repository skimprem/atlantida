      SUBROUTINE READLINW (NOMWIND,IROW,ICOL,L,LINE,CAP)
*     ===================  ------------------> <--- -->
* Reading a LINE*L from window at (IROW,ICOL) text position      
      USE MSFLIB
      Implicit none
      TYPE (rccoord)   CURPOS
      INTEGER*2        IROW, ICOL
      INTEGER*4        NOMWIND, L,  IDUMMY4, IOLDCOLOR, C12/#00 00 FF/
      CHARACTER(LEN=L) LINE
      LOGICAL*4        CAP, LOGDUMMY

* QWIN$FRAMEWINDOW - Unit number of the Main Frame Window

      LINE = ' '
      call settextposition (IROW,ICOL,CURPOS)
      call outtext (LINE)
      IOLDCOLOR = settextcolorrgb (C12)
      call settextposition (IROW,ICOL,CURPOS)
      LOGDUMMY = displaycursor($GCURSORON)
      READ (NOMWIND,"(A)")  LINE
*     READ (*,"(A)")  LINE        ! does not work
      LOGDUMMY = displaycursor($GCURSOROFF)
      IDUMMY4 = settextcolorrgb (IOLDCOLOR)
      IF (CAP)  CALL CAPLET (L,LINE)
*                    ------
*             write (*,*) line
      RETURN
      END