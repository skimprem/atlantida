SUBROUTINE STOPUSER ()
   INTEGER(4) :: L0=0

   ! call setmessageqq&
   ! &("Program terminated by User's request. Exit code ",&
   ! &QWIN$MSG_TERM)
   print *, 'Error code:', L0
   stop
END

SUBROUTINE STOP666 (L,TEXT,LP)
   Implicit none
   INTEGER(4) ::        L, LP,  L666=666
   CHARACTER(LEN=L) :: TEXT

!     TEXT(L-11:) = ' '
   IF (LP.GT.0) THEN
      WRITE (LP,*)  TEXT
      WRITE (LP,*) ' '
   END IF

   TEXT(L-11:L) = '.  Exit code'
   ! call setmessageqq (TEXT(1:L)//'________',QWIN$MSG_TERM)
   print *, 'Error code:', L666
   stop
   ! call exit ()
END