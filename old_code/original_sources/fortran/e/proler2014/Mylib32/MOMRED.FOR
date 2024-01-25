      SUBROUTINE MOMRED (LINE,FORMT,TIPMOM,SECLI,NOVMES,IGOD,MOM,
*     =================  ----------------------------------> <--
     1                   IDATE,MOMSTA,ERR)
*                        <---- -----> <--
* Moment from LINE according to format FORMT
* Convertion of it into MOM, s

* TIPMOM(3) - Type of moment in the NEXT LINES:
*  '2' - MAGELLAN2 format  'YYYY MMDD HHMM SS.SSS'
*          (any of four):  'YYYY MMDD HHMM SS.   '
*                          'YYYY MMDD HHMM SS    '
*                          'YYYY MMDD HHMM       '
*  'D' - DD MM HH MM [SS] Integer, DATE (DAY AND MONTH), Hours, Min.[Sec.]
*  'N' -   NNN HH MM [SS] Integer, DAY NUMBER,           Hours, Min.[Sec.]
*  '-' -       HH MM [SS] Integer, NO DATE               Hours, Min.[Sec.]
*  '#' - Moment = Line number (Moment=0 at first line if TIPMOM(2) is not 'T')
*        and in that case
*      TIPMOM(4) = 'D', 'H', 'M' or 'S' (Increment = 1 Day, Hour, Min or Sec)
*  'R' - Real value instead of a moment, and ih that case
*      TIPMOM(4) = 'D', 'H', 'M', 'S', or 'R' ('R' for X which is not Moment)

      Implicit none
      CHARACTER*78 LINE
      CHARACTER*40 FORMT
      CHARACTER*1  TIPMOM(6), TIP3, TIP4
      INTEGER*4    NOVMES, IGOD, MOM, IDATE, MOMSTA, IHMS, ND,
     1             MESMOM, MAGMOM
      INTEGER*2    MOMS(5), J, JS, JF
*                  1-Mes; 2-Day; 3-Hour; 4-Min; 5-Sec
      REAL*8       TIME
      LOGICAL*4    SECLI, ERR

*               write (*,*) 'TIPMOM=',TIPMOM,'  secli=',secli,' err=',err
*               write (*,*) 'line...', line(1:50)
*               write (*,*) 'formt=',formt
*               pause '(MOMRED)'
      ERR  = .FALSE.
      TIP3 = TIPMOM(3)
      TIP4 = TIPMOM(4)

      IF (TIP3.EQ.'R') THEN
        READ (LINE,FORMT,ERR=580)  TIME
        MOM = TIME                              ! TIP4='S'
        IF (TIP4.EQ.'D'.OR.TIP4.EQ.'R')         ! было не 'R', а ' '
     1                    MOM =(TIME-1.d0) * 86400.d0
        IF (TIP4.EQ.'H')  MOM = TIME * 3600.d0
        IF (TIP4.EQ.'M')  MOM = TIME * 60.d0
        MOM = MOM + MOMSTA
      ELSE IF (TIP3.EQ.'D'.OR.TIP3.EQ.'N'.OR.TIP3.EQ.'-') THEN
*                               write (*,*) 'moms',moms
*                               write (*,*) 'mom ',mom
*                               pause 'in MOMRED-D,N'
        MOMS(1) = 0
        MOMS(2) = 0
        MOMS(5) = 0
        JS = 1
        IF (TIP3.EQ.'N')  JS = 2
        IF (TIP3.EQ.'-')  JS = 3
        JF = 4
        IF (SECLI)        JF = 5
        READ (LINE,FORMT,ERR=580) (MOMS(J),J=JS,JF)
*                               write (*,*) 'dmhms',moms
*                               pause 'in MOMRED-D,N'
        IHMS = (MOMS(3)*100 + MOMS(4)) *100 + MOMS(5)
        IF (TIP3.EQ.'D'.OR.TIP3.EQ.'-') THEN
          IF (TIP3.EQ.'D'.AND.MOMS(1).NE.0.AND.MOMS(2).NE.0)
     1    IDATE = MOMS(1)*100 + MOMS(2)
*                               write (*,*) 'idate ihms',idate,ihms
*                               write (*,*) 'novmes igod',novmes,igod
          MOM   = MESMOM (IDATE,IHMS,NOVMES,IGOD)
*                 ------
        ELSE                     ! TIP3='N'
          ND  = MOMS(2)
          MOM = MAGMOM (ND,IHMS,NOVMES,IGOD)
*               ------
        END IF
      ELSE
        WRITE (*,"(' MOMRED: Wrong TIPMOM for lines [',A1,']')")  TIP3
        STOP '(Valid:  2, D, N, R or #)'
      END IF
*                               write (*,*) 'mom',mom
*                               pause 'end of MOMRED'
  600 RETURN
  580 ERR = .TRUE.
      GO TO 600
      END
