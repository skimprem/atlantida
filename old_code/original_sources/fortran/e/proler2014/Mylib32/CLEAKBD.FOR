      SUBROUTINE CLEAKBD ( )
*     ==================
* Clear keyboard buffer

                    !!!! NOTE !!!
* This subroutine does not work properly under QUICKWIN due to 
* there is no keyboard buffer and PEEKCHARQQ does not work.
      Implicit none
      INTEGER*2  J, KEY, RDKEY
      LOGICAL*4  LDUMMY, PEEKCHARQQ
      DO  J=1,16
        LDUMMY = peekcharqq()
        IF (LDUMMY)  KEY = RDKEY()
      END DO
      RETURN
      END
