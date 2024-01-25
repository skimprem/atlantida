      SUBROUTINE INTERFIX (PARM)
*     ===================
* Standartization of Time interval that must be in form 'DDDD_HH_MM_SS' 
* to read with BN, and PARM is after = adjustl(PARM)
* but is written in free form (f.e. 'DD H:MM:SS'),
* Separators can be as ' ' or ':'.
      Implicit none
      CHARACTER*16 PARM, WORK
      INTEGER*2    J, K, M1(4), M2(4)
      DATA         M1/1, 6, 9, 12/, M2/4, 7, 10, 13/	 

      WORK = ' '
      DO  K=1,16
        IF (PARM(K:K).EQ.':')  PARM(K:K) = ' '
      END DO

      DO  J=1,4
        PARM = adjustl(PARM)
*                  write (*,*)  'l k',l,k,' parm=',parm,' work=',work
        DO  K=2,16
          IF (PARM(K:K).EQ.' ') THEN
            WORK(M1(J):M2(J)) = PARM(1:K)
            PARM(1:K) = ' '
            EXIT
          END IF
        END DO
      END DO
      PARM = WORK
      RETURN		  
      END
