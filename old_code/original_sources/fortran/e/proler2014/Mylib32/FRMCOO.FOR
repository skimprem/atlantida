      SUBROUTINE FRMCOO (LR,MASK,LF,FMT,GRADLI,GRASEC,SYM,MUST,FOUND)
*     =================  ---------> <---------------- -------> <----
      USE MSFLIB
      Implicit none
      INTEGER*2     JM, LM
      INTEGER*4     LF, LR, L, J, J1, 
     1              L0/0/, L1/1/, L2/2/, L8/8/, L12/12/, L38/38/
      CHARACTER(LEN=LR) MASK
      CHARACTER(LEN=LF) FMT
      CHARACTER*1   SYM, MASKJ, MASKJ1, CHARS/'S'/,
     1              CHARI/'I'/, CHARF/'F'/, CHARM/'M'/
      CHARACTER*48  DIAGN/'Too few  M  in mask  MM SS'/
      LOGICAL*4     MUST, FOUND, GRADLI, GRASEC

*     LR - LENGTH OF MASK
*     LF - LENGTH OF FORMAT
* GRADLI = .FALSE.  XXXX.XXXX
*        = .TRUE.   XXXX MM.MMM    (GRASEC = .FALSE.)
*                   XXXX MM SS.SS  (GRASEC = .TRUE.)
      J = 1
      L = 1
*                      write (*,*) 'FRMCOO: sym=',sym,'  must=',must
*                      write (*,*) ' fmt=',fmt
*                      write (*,*) 'mask=',mask

      CALL MASFMT (LR,MASK,LF,FMT,J,L,SYM,L8,CHARI,L1,L0,MUST,J1)
*          ------
*                      write (*,*) ' fmt=',fmt
      IF (J1.EQ.0) THEN
        FOUND  = .FALSE.
      ELSE
        FOUND  = .TRUE.
        MASKJ  = MASK(J:J)
        MASKJ1 = MASK(J+1:J+1)
        IF (MASKJ.EQ.'.'.OR.(MASKJ.NE.'M'.AND.MASKJ1.NE.'M')) THEN
          GRADLI = .FALSE.
          IF (MASKJ.EQ.'.') THEN
            J = 1
            L = 1
            CALL MASFMT (LR,MASK,LF,FMT,J,L,SYM,L12,CHARF,L1,L1,MUST,J1)
*                ------
          ELSE
            J = 1
            L = 1
            CALL MASFMT (LR,MASK,LF,FMT,J,L,SYM,L8,CHARI,L1,L1,MUST,J1)
*                ------
          END IF
*              write (*,*) fmt,J
        ELSE
          GRADLI = .TRUE.
          JM = J
          LM = L

          CALL MASFMT (LR,MASK,LF,FMT,J,L,CHARM,L2,CHARI,L0,L0,MUST,J1)
*              ------
          IF (MASK(J:J).EQ.'.') THEN
            GRASEC = .FALSE.
            J = JM
            L = LM
            CALL MASFMT (LR,MASK,LF,FMT,J,L,CHARM,L8,CHARF,L0,L1,
*                ------
     1                   MUST,J1)
          ELSE
           GRASEC = .TRUE.
           IF (J-J1.NE.2)  CALL STOP666 (L38,DIAGN,L0)
*                               -------
           CALL MASFMT (LR,MASK,LF,FMT,J,L,CHARS,L8,CHARF,L0,L1,MUST,J1)
*               ------
          END IF
        END IF
      END IF

      RETURN
      END
