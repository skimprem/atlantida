      SUBROUTINE MASFMT (LR,MASK,LF,FMT,JJ,LL,SYM,LIMS,TIP,
*     =================  ------> <----------> ----------->
     1                   IOPEN,ICLOS,MUST,J1)
*                        ---------------> <-
* Generating READ/WRITE format from mask
      Implicit none
      INTEGER*4    LR, LF, JJ, LL, LIMS, IOPEN, ICLOS, J1,
     1             J, J2, J9, JP,
     2             L0/0/, L29/29/, L35/35/, L41/41/, L46/46/
      INTEGER*2    NUMDEC, LENGTH, NETU
      CHARACTER*1  SYM, TIP
      CHARACTER*3  SYMSYM
      CHARACTER(LEN=LF) FMT
      CHARACTER(LEN=LR) MASK
      LOGICAL*4    MUST

*  MASK - Заданная маска
*    LR - Фактически возможная длина маски
*    LF - Длина цепочки с форматом
*    JJ - Позиция (байт), с которой начинается анализ маски
*    LL - Позиция (байт), с которой начинается запись в формат
*   SYM - Символ, которым обозначен нужный код в маске
*  LIMS - Предельно допустимое число символов в маске
*  TYPE - Тип формата:  'I' - Integer,  'F' - Real,  'A' - Character
* IOPEN = 1 - нужно открыть скобку формата,  0 - не нужно
* ICLOS = 1 - нужно закрыть скобку формата,  0 -  "   "
*  MUST = .TRUE. - эта маска должна быть, .FALSE. - может и не быть

*        На выходе:
*     J1 - Первый байт, где найден этот символ (=0, если не найден)
*    FMT - Вычисляемый формат (модифицируется)
* JJ и LL увеличиваются (JJ = последний байт с этим символом + 1)

*  MASK - Given mask
*    LR - Mask length
*    LF - Allowed length of Format string
*    JJ - First Byte in MASK where analysis of it begins
*    LL - Byte in Format string FMT, where it is need to write specification
*   SYM - Character denoting wanted code in MASK
*  LIMS - Limit to number of those characters in MASK
*   TIP - Format type:  'I' - Integer,  'F' - Real,  'A' - Character
* IOPEN = 1 - To open  parenthesis in FMT,  0 - it's no need
* ICLOS = 1 - To close parenthesis in FMT,  0 - it's no need
*  MUST = .TRUE. - Character SYM must be in MASK, .FALSE. - can be absent
*      At return:
*    J1 - First byte (from MASK(1:1) where SYM is found, (=0 if not found)
*   FMT - Generated Format (is modified here)
* JJ and LL increase (JJ = last_byte_with_SYM + 1),
*                     JJ-J1 is length of SYM sequence, may be point within

      IF (TIP.NE.'I'.AND.TIP.NE.'F'.AND.TIP.NE.'A')
     1    STOP 'MASFMT trap: invalid TYPE'

      SYMSYM = SYM//SYM//SYM
      J1     = index(MASK(JJ:LR),SYM)
*                                    write (*,*) 'MASFMT:'
*                                    write (*,*)  mask
      IF (J1.LE.0) THEN
        J1 = 0
        IF (MUST) THEN
          MASK = 'Missing  '//SYMSYM//'... in mask'
          CALL STOP666 (L35,MASK,L0)
*              -------
        END IF
      ELSE
        J1 = J1 + JJ - 1                     ! J1   first byte with 'SYM'
        DO  J=J1,LR
          J2 = J                             ! J2-1  last byte with 'SYM'
          IF (MASK(J:J).NE.SYM)  EXIT        ! but ".SYM" can be farther
        END DO

        IF (TIP.EQ.'F') THEN
          J9 = max0(J1-1,1)
          JP = index(MASK(J9:J2),'.')
          IF (JP.LE.0) THEN
            MASK = 'Missing decimal point for ' // SYMSYM
            CALL STOP666 (L41,MASK,L0)
*                -------
          ELSE
            JP = JP + J9 - 1
* Поля двух чисел с разными символвми могут примыкать друг к другу влотную. 
*      Если при этом на стыке "точка", программа относит ее к левому полю.
*      Поэтому проверим, не было ли точки перед J1:
            IF (JP.NE.J2.AND.MASK(J2:J2).EQ.'.') THEN ! blank and point before field
              MASK = 'Two points in '//SYMSYM
              CALL STOP666 (L29,MASK,L0)
*                  -------
            END IF
          END IF
          IF (JP.LT.LR) THEN
            DO  J=JP+1,LR
              J2 = J
              IF (MASK(J:J).NE.SYM)  EXIT        ! J2-1  last byte with 'SYM'
            END DO
          END IF
        END IF
*                                  write (*,*)  '123456789 123456789 1'
*                                  write (*,*)  mask
*                                  write (*,*)  '      jj jp',jj,jp
*                                  pause ' '
        IF (IOPEN.EQ.1) THEN
          FMT(LL:LF) = '('
          LL = LL + 1
          IF (LL.GT.LF)  STOP 'MASFMT trap: "(" outside'
        END IF
        NETU = J1 - JJ
        IF (NETU.GT.0) THEN
          WRITE (FMT(LL:LF),"(I3.3,'X,')")  NETU
          LL = LL + 5
          IF (LL.GT.LF) THEN
            MASK = 'MASFMT: too long format'
            CALL STOP666 (L35,MASK,L0)
*                -------
          END IF
        END IF

        IF (J2-J1.GT.LIMS) THEN
          WRITE (*,166)  SYMSYM,LIMS
  166     FORMAT (/50X,' Mask',A4,' is cut to',I3,' bytes'/)
          call beepqq (500,200)
          J2 = J1 + LIMS
        END IF

        LENGTH = J2 - J1
*                                 write (*,*) 'fmt=',fmt
*                                 write (*,*) '  tip leng',tip,length
*                                 pause ' '
        WRITE (FMT(LL:LF),"(A1,I2.2,',')")  TIP,LENGTH
        LL = LL + 4
        IF (LL-1.GT.LF) THEN
          MASK = 'MASFMT: too long format'
          CALL STOP666 (L35,MASK,L0)
*              -------
        END IF
        IF (TIP.EQ.'F') THEN
          NUMDEC = J2 - JP - 1
          IF (NUMDEC.GT.9)  NUMDEC = 9
          WRITE (FMT(LL-1:LF),"('.',I1,',')")  NUMDEC  ! (LL-1 overwrites the comma)
          LL = LL + 2
          IF (LL-1.GE.LF) THEN
            MASK = 'MASFMT: too long format as a whole'
            CALL STOP666 (L46,MASK,L0)
*                -------
          END IF
        END IF
        IF (ICLOS.EQ.1)  FMT(LL-1:LF) = ')'
        JJ = J2
      END IF
*                     write (*,*) '      tip=',tip
*                     write (*,*) '   format=',fmt
*                     pause ' '
      RETURN
      END
