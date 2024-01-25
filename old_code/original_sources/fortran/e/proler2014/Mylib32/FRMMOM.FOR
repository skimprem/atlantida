      SUBROUTINE FRMMOM (LR,MASK,LF,FMT,TIPMOM,SECLI,MUST)
*     =================             <---------

* LR - Length of MASK
* LF - Length of Format string

* TIPMOM(1) - Type of moment in the FILE LEADER:
*  '2' - Format as        'YYYY MMDD HHMM SS.SSS'
*        in MAGELLAN's    'YYYY MMDD HHMM SS.   '
*        input files      'YYYY MMDD HHMM SS    '
*          (any of five): 'YYYY MMDD HHMM       '
*                         'YYYY MMDD|'
*  'S' - Standard date: DD_MM_GGGG ('_' can be any character)
*  'Q' - No Leader
*  '-' - No Leader, no moments: Moments since 01/01 2000 ('#' in first mask)
*  'R' - Real argument which is not a moment
*  'W' - Wenzel's format (omit first lines until '77777777' etc)
*  'L' - ACC-card L154 format (for VIB1.EXE program)
* TIPMOM(2) - Additional information if it is need
*        It can be, when TIPMOM(1)='-'

* TIPMOM(3) - Type of moment in the NEXT LINES:
*  '2' - Format as        'YYYY MMDD HHMM SS.SSS'
*        in MAGELLAN's    'YYYY MMDD HHMM SS.   '
*        input files      'YYYY MMDD HHMM SS    '
*          (any of five): 'YYYY MMDD HHMM       '
*                         'YYYY MMDD|'
*      TIPMOM(4) =  'N' ('DDMM')  or  'Y' ('MMDD')
*  'D' - DD MM HH MM [SS] Integer, DATE (DAY AND MONTH), Hours, Min.[Sec.]
*  'N' -   NNN HH MM [SS] Integer, DAY NUMBER,           Hours, Min.[Sec.]
*  '-' -       HH MM [SS] Integer, NO DATE               Hours, Min.[Sec.]
*  '#' - Moment = Line number and in that case
*      TIPMOM(4) = 'D', 'H', 'M' or 'S' (Increment = 1 Day, Hour, Min or Sec)
*  'R' - Real value instead of a moment, and in that case
*      TIPMOM(4) =  'R'

* TIPMOM(5 and 6) - Reserved

* SECLI = .TRUE. - There are Seconds in Moment

      USE MSFLIB
      Implicit none
      INTEGER*4     LR, LF,  JJ, LL, J1, IDUMMY4,
     1              L0/0/, L1/1/, L2/2/, L3/3/, L15/15/, L51/51/
      CHARACTER*1   TIPMOM(6),  CHARD/'D'/, CHARM/'M'/, CHARN/'N'/,
     1              CHARH/'H'/, CHARI/'I'/, CHARF/'F'/
      CHARACTER*40  FMT
      CHARACTER(LEN=LR) MASK
      CHARACTER*51  DIAGN1/'Mask MM for minutes is in a wrong place'/,
     1              DIAGN2/'Missing 2nd character for D, H, M, or S'/
      LOGICAL*4     MUST, SECLI, ERROR

      ERROR  = .FALSE.
*                       write (*,*) 'mask=',mask
*                       write (*,*) 'tipmom=',tipmom
*                       write (*,*) ' '
*                       pause 'FRMMOM called'
      JJ = index (MASK(1:LR),'YYYY ')
      IF (JJ.GT.0)  MASK(JJ:JJ+3) = 'GGGG'
      JJ = index (MASK(1:LR),'GGGG MMDD HHMM') +
     1     index (MASK(1:LR),'GGGG NNNN HHMM')
      IF (JJ.GT.0) THEN
        TIPMOM(3) = '2'
        WRITE (FMT,"('(',I3.3,'X,A14)')")  JJ-1
        IF (index (MASK(JJ+15:LR),'SS').GT.0)     FMT(8:9) = '18'
        IF (index (MASK(JJ+15:LR),'SS.SSS').GT.0) FMT(8:9) = '21'
        IF (index (MASK(1:LR),'MMDD NNNN').GT.0) THEN
          TIPMOM(4) = 'Y'
        ELSE
          TIPMOM(4) = 'N'
        END IF
      ELSE
        JJ = 1
        LL = 1
        IF (index (MASK(1:LR),'HH MM').GT.0
     1  .OR.index (MASK(1:LR),'HHMM') .GT.0) THEN    ! TIPMOM(3)='D' or 'N'
          IF (index (MASK(1:LR-8),'DD MM').GT.0
     1    .OR.index (MASK(1:LR),'DDMM') .GT.0) THEN
            TIPMOM(3) = 'D'
            CALL MASFMT (LR,MASK,LF,FMT,JJ,LL,CHARD,L2,CHARI,L1,L0,
*                ------
     1                   MUST,J1)
            CALL MASFMT (LR,MASK,LF,FMT,JJ,LL,CHARM,L2,CHARI,L0,L0,
*                ------
     1                   MUST,J1)
            IF (MASK(JJ-2:JJ-1).NE.'MM') ERROR = .TRUE.
          ELSE IF (index (MASK(1:LR),'N').GT.0) THEN
            TIPMOM(3) = 'N'
            CALL MASFMT (LR,MASK,LF,FMT,JJ,LL,CHARN,L3,CHARI,L1,L0,
*                ------
     1                   MUST,J1)
          ELSE
            write (*,*)  'mask=',mask
**            IDUMMY4 = messageboxqq ("No date in the mask"C, " "C,
**     1            MB$OK.OR.MB$DEFBUTTON1.OR.MB$ICONINFORMATION)
            TIPMOM(3) = '-'
          END IF
          IF (TIPMOM(3).EQ.'D'.OR.TIPMOM(3).EQ.'N') THEN
            CALL MASFMT (LR,MASK,LF,FMT,JJ,LL,CHARH,L2,CHARI,L0,L0,
*                ------
     1                   MUST,J1)
            IF (MASK(JJ-2:JJ-1).NE.'HH')  ERROR = .TRUE.
**            IF (MASK(JJ+1:JJ+1).NE.'M')  CALL STOP666 (L51,DIAGN1,L0)
*                                             -------
            CALL MASFMT (LR,MASK,LF,FMT,JJ,LL,CHARM,L2,CHARI,L0,L1,
*                ------
     1                   MUST,J1)
            IF (MASK(JJ-2:JJ-1).NE.'MM')  ERROR = .TRUE.
            IF (index (MASK(JJ+1:JJ+1),'S').GT.0) THEN
              SECLI = .TRUE.
              IF (MASK(JJ:JJ).EQ.'S') THEN
                FMT(LL-1:LF) = ',I2)'
              ELSE
                FMT(LL-1:LF) = ',1X,I2)'
                IF (MASK(JJ+1:JJ+2).NE.'SS')  ERROR = .TRUE.
              END IF
            ELSE
              SECLI = .FALSE.
            END IF
          ELSE
*                     pause 'FRMMOM - no date'
            JJ = 1
            LL = 1
            CALL MASFMT (LR,MASK,LF,FMT,JJ,LL,CHARH,L2,CHARI,L1,L0,
*                ------
     1                   MUST,J1)
            FMT(LL-1:LF) = ',1X,I2)'

            IF (index (MASK(JJ+4:JJ+4),'S').GT.0) THEN
              SECLI = .TRUE.
              IF (MASK(JJ+3:JJ+4).EQ.'SS') THEN
                FMT(LL+5:LF) = ',I2)'
              ELSE
                FMT(LL+5:LF) = ',1X,I2)'
                IF (MASK(JJ+4:JJ+5).NE.'SS')  ERROR = .TRUE.
              END IF
            ELSE
              SECLI = .FALSE.
            END IF
          END IF
        ELSE
          IF (index (MASK(1:LR),'R.'). GT.0)  TIPMOM(4) = 'R'
          IF (index (MASK(1:LR),'D.'). GT.0)  TIPMOM(4) = 'D' ! DDD.DD (days)
          IF (index (MASK(1:LR),'H.'). GT.0)  TIPMOM(4) = 'H' ! HHH.HH (hours)
          IF (index (MASK(1:LR),'M.'). GT.0.AND.
     1        index (MASK(1:LR),'H M').LE.0.AND.
     2        index (MASK(1:LR),'HM') .LE.0)  TIPMOM(4) = 'M' ! MMM.MM (min.)
          IF (index (MASK(1:LR),'SSS.').GT.0) TIPMOM(4) = 'S' ! SSS.SS (sec.)

          CALL MASFMT (LR,MASK,LF,FMT,JJ,LL,TIPMOM(4),L15,CHARF,L1,L1,
*              ------
     1                 MUST,J1)
*                                  write (*,*) '         fmt=',fmt
*                                  pause '(FRMMOM)'
        END IF
      END IF

**      IF (ERROR)
**     1  CALL STOP666 (L51,DIAGN2,L0)
*            -------
*                    write (*,*) 'fmt     =',fmt
*                    write (*,*) 'tipmom  =',tipmom
*                    write (*,*) ' '
*                    pause 'FRMMOM ended'
      RETURN
      END
