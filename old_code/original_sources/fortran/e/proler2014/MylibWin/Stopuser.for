      SUBROUTINE STOPUSER ()
*     ===================
      USE MSFLIB
      INTEGER*4 L0/0/

      call setmessageqq
     1    ("Program terminated by User's request. Exit code ",
     2     QWIN$MSG_TERM)
      call exit (L0)
      END

      SUBROUTINE STOP666 (L,TEXT,LP)
*     ==================
      USE MSFLIB
      Implicit none
      INTEGER*4        L, LP,  L666/666/ 
      CHARACTER(LEN=L) TEXT

*     TEXT(L-11:) = ' '
      IF (LP.GT.0) THEN
        WRITE (LP,*)  TEXT
        WRITE (LP,*) ' '
      END IF

      TEXT(L-11:L) = '.  Exit code'
      call setmessageqq (TEXT(1:L)//'________',QWIN$MSG_TERM)
      call exit (L666)
	call exit ()
	
	 
      END
