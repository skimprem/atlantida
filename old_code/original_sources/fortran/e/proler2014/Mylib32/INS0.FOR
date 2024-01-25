*      CHARACTER*80 LINE
*      INTEGER*2    J
*
*      DO  J=1,32000
*        READ(1,"(A80)",END=200)  LINE
*        CALL INS0 (10,LINE(6:14))
**            ----
*        WRITE (2,"(A80)") LINE
*      END DO
*  200 STOP
*      END

      SUBROUTINE INS0 (N,LINE)
*     ===============
* Convertion  ' -.' ---> '-0.'  and   ' .' ---> '0.'
      Implicit none
      INTEGER*4  N
      INTEGER*2  J
      CHARACTER (LEN=N) LINE
      IF (N.GT.1) THEN
        IF (LINE(1:2).EQ.' .')  LINE(1:1) = '0'
      END IF
      IF (N.GE.3) THEN
        DO  J=3,N
          IF (LINE(J:J).EQ.'.') THEN
            IF (LINE(J-2:J-1).EQ.' ')  LINE(J-1:J-1) = '0'
            IF (J.GT.3) THEN
              IF (LINE(J-3:J-1).EQ.'  -')  LINE(J-2:J-1) ='-0'
            END IF
          END IF
        END DO
      END IF
      RETURN
      END
