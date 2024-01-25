      SUBROUTINE OPISFF (LR,MASK,LF,ID,NF,LONADO,IROW0,FILNAM,
*     =================  ----------------------------------->
     1                   FMTA,FMTDMG,FMTT,FMT,
*                        <-------------------
     2                   TIPMOM,GRADLI,GRASEC,SECLI,M1)
*                        <------------------------- ->

*      ------OPISFF ------          INDAT
*      |       |    |    |         |      |
*    RDMASK  FRMMOM |  FRMCO     MOMRED FUNRED
*               \   |  /
*                MASFMT
*    EXT - Extention of Filename
*     LR - Length of each mask
*   MASK - Two lines with defaulted masks
*     LF - Length of string for a format
*     ID - Characters-identifiers for functions (for example, 'X' or '1')
*     NF - Number of input functions
* LONADO = .TRUE. when function Y must be (2nd mask)
*     M1 - Reference number of Input File
*         At return:
*   MASK - Two lines with specified defaulted masks for data reading
*   FMTA - Format for Profile Name (FMTA='N' - if no leader is in the file)

* FMTDMG - Format for initial moment (in the leader)
*                            For example, '(I2,1X,I2,1X,I4)' for 'DD/MM_YYYY'
*           When 'A' is in the format, the year is in MASK(1) - see MASK.HLP

*   FMTT - Format for moment in each line of the file
*            When 'T1' in the format, Moment = Line number - 1.
*            When 'B'  in the format, it is the same and "No Leader" as well,
*                 so MOMSTA = 01/01 2000 £.
*            In these two cases the time unit is specified in mask:
*                 #H - hours or #D - days (CHINKR = FMTT(6:6))

*    FMT - Format for functions ID(1) ... ID(NF)
*     NF - Real number of functions

* TIPMOM(1) - Type of moment in the FILE LEADER
*            ('YYYY' has been replaced by 'GGGG' in RDMASK):
*  '2' - Format as        'GGGG MMDD HHMM SS.SSS'
*        in MAGELLAN's    'GGGG MMDD HHMM SS.   '
*        input files      'GGGG MMDD HHMM SS    '
*          (any of five): 'GGGG MMDD HHMM       '
*                         'GGGG MMDD|'
*  '3' - Format in .GC3   'YYYYMMDD HHMMSS.SS'
*  'S' - Standard date: DD_MM_GGGG ('_' can be any character)
*  'Q' - No Leader
*  '-' - No Leader, no moments: Moments since 01/01 2000 ('#' in first mask)
*  'R' - No leader, argument X is no time
*  '*' - No leader, free format for X and Y
*  'W' - Wenzel's format (omit first lines until '77777777' etc)
*  'L' - ACC-card L154 format (for VIB1.EXE program)

* TIPMOM(2) - Additional information if it is need
*        It can be, when TIPMOM(1)='-' :

* TIPMOM(3) - Type of moment in the NEXT LINES:
*            ('YYYY' has been replaced by 'GGGG' in RDMASK):
*  '2' - Format as        'GGGG MMDD HHMM SS.SSS'
*        in MAGELLAN's    'GGGG MMDD HHMM SS.   '
*        input files      'GGGG MMDD HHMM SS    '
*          (any of five): 'GGGG MMDD HHMM       '
*                         'GGGG MMDD|'  (No bytes are read to the right of '|')
*  '3' - Format in .GC3   'YYYYMMDD HHMMSS.SS'
*  'D' - DD MM HH MM [SS] Integer, DATE (DAY AND MONTH), Hours, Min.[Sec.]
*  'N' -   NNN HH MM [SS] Integer, DAY NUMBER,           Hours, Min.[Sec.]
*  '-' -       HH MM [SS] Integer, NO DATE               Hours, Min.[Sec.]
*  '#' - Moment = Line number and in that case
*      TIPMOM(4) = 'D', 'H', 'M' or 'S' (Increment = 1 Day, Hour, Min or Sec)
*  'R' - Real value instead of a moment, and in that case
*      TIPMOM(4) = 'D', 'H', 'M', 'S', or ' ' (' ' for X which is not Moment)

* TIPMOM(5 and 6) - Reserved

*  SECLI = .TRUE. when seconds are in moments
* LONADO = .TRUE. when a function 'Y' is found in 2nd mask

*                             Specification for coordinates
* GRADLI = .FALSE.  XXX.XX
*        = .TRUE.   XXX MM.MMM   (DEG_MIN)        (GRASEC = .FALSE.)
*                   XXX MM SS.SS (DEG_MIN_SEC)    (GRASEC = ..TRUE.E.)
*                   GRASEC must be the same for all functions, IF (GRADLI)
      USE MSFLIB
      Implicit none
      INTEGER*2     IROW0, IROW
      INTEGER*4     LR, LF, NF, M1,  J, JL, JJ, J1, LL,
     1              L0/0/, L1/1/, L2/2/, L4/4/, L5/5/
      CHARACTER*1   ID(NF), TIPMOM(6), LINE1(120), MASK11,
     1              CHARD/'D'/, CHARM/'M'/, CHARG/'G'/, CHARP/'P'/,
     2              CHARN/'N'/, CHARI/'I'/, CHARA/'A'/
      CHARACTER*40  FMTA, FMTDMG, FMTT, FMT(NF)
      CHARACTER(LEN=LR) MASK(2)
      CHARACTER*10  FMTL/'(A120)'/
      CHARACTER*24  BLANK24/' '/
      CHARACTER*(*) FILNAM
      CHARACTER*60  TEXT(2)
      CHARACTER*120 LINEIN
      LOGICAL*4     LONADO, GRADLI(NF), GRASEC(NF), SECLI, FOUND, NADO,
     1              TRU/.TRUE./, FALS/.FALSE./
      EQUIVALENCE  (LINEIN,LINE1(1))
      SAVE          FMTL, TEXT
      DATA          TEXT/'DATE, ProfileName:',
     1                   'MOMENT and DATA:   '/

      WRITE (FMTL(3:5),'(I3)')  LR

      IF (MASK(1)(1:1).NE.'W')  REWIND M1
      TIPMOM = ' '
*                         LINE  1
*                         ~~~~~~~
      READ (M1,FMTL)  LINEIN
      IROW = IROW0 - 2
      CALL RDMASK (LR,LINEIN,MASK(1),TEXT(1),L1,FILNAM,BLANK24,J1)
*          ------
      FOUND  = .FALSE.
      MASK11 = MASK(1)(1:1)
      J = index (MASK(1),'Q ')
      IF (J.GT.0) THEN
        TIPMOM(1) = 'Q'
        TIPMOM(2) = 'Q'
        REWIND M1
*       ------
      END IF

      SELECT CASE (MASK11)
      CASE('W')               ! Wenzel's last format ("2")
*|123456789 123456789 123456789 123456789 123456789 123456789 123456789 1
*|C************************************************************************
*|extn              1.00000    1.0000     .0000         1 BLOCK 001
*|7777              0.0000
*|19830101 120000    70.000
        TIPMOM(1)    = 'W'
        MASK(2)(1:1) = 'W'
        DO  JL=1,32000
          READ (M1,FMTL)  LINEIN
          IF (LINEIN(1:4).EQ.'7777')  EXIT
        END DO
      CASE ('L')
        TIPMOM(1) = 'L'
        FMTDMG    = '(Z1,1R1.1)'
        FOUND     = .TRUE.
      CASE ('R')
        TIPMOM(1) = 'R'
        TIPMOM(3) = 'R'
      CASE ('*')
        TIPMOM(1) = '*'
        TIPMOM(3) = '*'
        FMT(1)    = MASK(1)
        FOUND     = .TRUE.
      END SELECT

      IF (TIPMOM(1).NE.'*') THEN
        IF (.NOT.FOUND) THEN
          J = index (MASK(1),'GGGG MMDD') - 1
          IF (J.GE.0) THEN
            TIPMOM(1) = '2'
            WRITE (FMTDMG,"('(',I3.3,'X,A21)')")  J
*                            1     4  567890
            IF (J.EQ.0)  FMTDMG(2:6) = ' '
*           IF (index (MASK(1),'GGGG MMDD HHMM').GT.0)
*    1                 FMTDMG(8:9) = '14'
*           IF (index (MASK(1),'GGGG MMDD HHMM SS').GT.0)
*    1                 FMTDMG(8:9) = '17'
            IF (index (MASK(1),'GGGG MMDD HHMM SS.S').GT.0)
     1                 FMTDMG(8:9) = '19'
            FOUND = .TRUE.
          ELSE IF (index (MASK(1),'GGGGMMDD HHMM').GT.0) THEN
            TIPMOM(1) = '3'
            TIPMOM(3) = '3'
            FMTDMG = '(16X,A18) '
            FMTT   = FMTDMG
          END IF
        END IF
*                  write (*,*)  'L I N E   1:'
*                  write (*,*)  mask(1)
*                  write (*,*) 'fmtdmg=',fmtdmg
*                  write (*,*) 'tipmom=',tipmom
*                  write (*,*) '-----------------------------------'

*                         LINE  2
*                         ~~~~~~~
        READ (M1,FMTL)  LINEIN
        IROW = IROW0 + 2
        IF (TIPMOM(1).EQ.'Q') THEN
          MASK(2) = MASK(1)
        ELSE
	    CALL RDMASK (LR,LINEIN,MASK(2),TEXT(2),L2,FILNAM,BLANK24,J1)
*              ------
*                  write (*,*)  'L I N E   2:'
*                  write (*,*)  'nf',nf,'       id=',id
*                  write (*,*)  mask(2)
*                  write (*,*) '-----------------------------------'
*                  pause '(OPISFF)'
        END IF
        REWIND M1

        IF (TIPMOM(1).NE.'*'.AND.TIPMOM(1).NE.'W'.AND.TIPMOM(1).NE.'L')
     1  THEN
          IF (TIPMOM(1).EQ.'R')  TIPMOM(4) = MASK(2)    ! (1st symbol)
* Check if the format is BLN-type
            JJ = 1
            LL = 1
            CALL MASFMT (LR,MASK(1),LF,FMTDMG,JJ,LL,CHARN,L5,CHARI,
*                ------
     1                   L1,L1,FALS,J1)
          IF (J1.GT.0) THEN                            ! 'I' is found
            WRITE (*,*) '(Input File - in BLN-format)'
            DO  JJ=1,LR
              IF (MASK(1)(JJ:JJ).NE.'N')  MASK(1)(JJ:JJ) = ' '
            END DO
          ELSE IF (index (MASK(1),'#').GT.0) THEN
            TIPMOM(1) = '-'

          ELSE IF (TIPMOM(1).NE.'W'.AND.TIPMOM(1).NE.'X'.AND.
     1             TIPMOM(1).NE.'2'.AND.TIPMOM(1).NE.'3') THEN
            JJ = 1
            LL = 1
*           IF (TIPMOM(1).NE.'R')
            CALL MASFMT (LR,MASK(1),LF,FMTDMG,JJ,LL,CHARD,L4,CHARI,
*                ------
     1                   L1,L0,TRU,J1)
            CALL MASFMT (LR,MASK(1),LF,FMTDMG,JJ,LL,CHARM,L2,CHARI,
*                ------
     1                   L0,L0,FALS,J1)

            CALL MASFMT (LR,MASK(1),LF,FMTDMG,JJ,LL,CHARG,L4,CHARI,
*                ------
     1                   L0,L1,FALS,J1)

            IF (J1.EQ.0.AND.TIPMOM(1).NE.'2') THEN         ! no GG in mask denotes "No Leader"
              TIPMOM(1) ='-'
              IF (index (MASK(1),'T').GT.0)  TIPMOM(2) = 'T'
            ELSE
              IF (TIPMOM(1).NE.'R')  TIPMOM(1) ='S'
              JJ = 1
              LL = 1
              CALL MASFMT (LR,MASK(1),LF,FMTA,JJ,LL,CHARP,L5,CHARA,
*                  ------
     1                     L1,L1,FALS,J1)
            END IF
          END IF
*                                             Moment in lines 2...
          J = index (MASK(2),'#')
          IF (J.GT.0) THEN
            TIPMOM(3) = '#'
            TIPMOM(4) = MASK(2)(J+1:J+1)
          ELSE IF (TIPMOM(1).NE.'3') THEN
*                  write (*,*) 'dmg=',fmtdmg,'  fmtt=',fmtt
*                  write (*,*) 'tipmom,secli',tipmom,secli
*                  write (*,*) 'mask2=',mask(2)
            CALL FRMMOM (LR,MASK(2),LF,FMTT,TIPMOM,SECLI,TRU)
*                ------
*                  write (*,*) 'dmg=',fmtdmg,' tt=',fmtt
*                  write (*,*) 'tipmom,secli',tipmom,secli
          END IF
*                  pause '11111111111111111111111111111111111111'
          IF (TIPMOM(3).EQ.'R')
     1      CALL FRMMOM (LR,MASK(2),LF,FMTT,TIPMOM,SECLI,TRU)
*                ------
*                   write (*,*) 'OPISFF - Formats:'
*                  write (*,"(1x,A40)") fmta, fmtdmg
*                  write (*,256) fmtt,tipmom,secli
* 256              format (' Moment'/ a41,' tipmom=',6a1,' secli=',L1)
*                  pause '(OPISFF)'
*                  write (*,*) 'Coordinates'
*                                                       Functions:
          NADO = .TRUE.
*                  write (*,*)  'OPISFF before FRMCOO: id=',id

          DO J=1,NF
            IF (J.GE.2)  NADO = .FALSE.
            CALL FRMCOO (LR,MASK(2),LF,FMT(J),GRADLI(J),GRASEC(J),
*                ------
     1                   ID(J),NADO,FOUND)
            IF (.NOT.FOUND)  EXIT
*                  write (*,"(1x,a40,' ... ',A1)") fmt(j),id(j)
            IF (J.EQ.2.AND.FOUND)  LONADO = .TRUE.
          END DO
*                  write (*,*) 'tipmom=',tipmom
*                  write (*,*) ' '
*                  pause 'OPISFF ended'
          IF (.NOT.FOUND)  NF = NF - 1
        END IF
      END IF
      RETURN
      END
