      SUBROUTINE ENDPRG (PRGNAM)
*     =================
      USE MSFLIB
      Implicit none
      INTEGER*4    L55/55/, L,i
	CHARACTER(*) PRGNAM
      CHARACTER*58 PERFECT/'Normal termination of '/
*                           123456789 123456789 12
      L = len_trim(PRGNAM)
      CALL CAPLET (L,PRGNAM)
*          ------
*     L = systemqq ("HH (NULL, NULL, HH_CLOSE_ALL, 0)") 
**      CALL MUSVOLNA ()
*          --------
      PERFECT(23:58) = PRGNAM
      L = len_trim(PERFECT)
      PERFECT = PERFECT(1:L)//'. Exit code '
      PERFECT = trim(PERFECT)
      call setmessageqq (PERFECT,QWIN$MSG_TERM)
      call exit(L55)
      close(10)
	stop' '
      
      END
