      SUBROUTINE CHTIM (CMOM,MAG,ERROR,JD45,IVREM,TIM)
*     ================  -------> <---> <-------------
* CMOM (character*21) ออออ> | JD45  (integer*4) - Num. of days since 31/12 1945
*                           | IVREM (integer*4), ms from begin of day JD45
* CMOM ('yyyy mmdd hhmm ss.sss')
*        123456789 123456789 1
* JD45 = -1 for 30/12 1945
*         0 for 31/12 1945
*         1 for 01/01 1946 etc
      Implicit none
      CHARACTER*21 CMOM
      CHARACTER*1  MAG
      CHARACTER*4  GODOLD/'-100'/
      INTEGER*4    JD45, IVREM,  IH, MINUT, ISEC, IERR, L0/0/, L47/47/
      REAL*8       TIM
      INTEGER*2    IGOD, MES, IDEN, L
      CHARACTER*47 DIAGN/'CHMOM: Missing a year in 1st moment'/
      LOGICAL*4    ERROR

      ERROR = .FALSE.
      IF (CMOM.EQ.' ')         CMOM      = '1945 1231'       ! TIM=0.d0
      IF (CMOM(1:4).EQ.' ')    CMOM(1:4) = GODOLD
      IF (CMOM(1:4).NE.GODOLD) GODOLD    = CMOM(1:4)
      IF (GODOLD.EQ.' ')  CALL STOP666 (L47,DIAGN,L0)
*                              -------
      L = index(CMOM,'|')
      IF (L.GT.0)  CMOM(L:21) = '0000000000000000' 

      READ (CMOM,"(BZ,I4,2(1X,2I2),1X,I2,1X,I3)",IOSTAT=IERR)
*                        4       14  15 17 18 21
     1             IGOD,MES,IDEN,IH,MINUT,ISEC,IVREM
      IF (IERR.EQ.0) THEN
*                     write (6,*) 'cmom      mag  ', cmom,' ',mag
*                     write (6,*) 'ig im id', igod,mes,iden
*                     write (6,*) 'h m s.s', ih,MINUT,isec,ivrem
*                     write (6,*) 'ivrem',ivrem
        IVREM = IVREM + (((IH*60) + MINUT)*60 + ISEC)*1000
*                     write (6,*) 'ivrem',ivrem
        IF (MAG.EQ.'Y') THEN
          MES = 1
          READ (CMOM(6:9),"(I4)")  IDEN
        END IF
        IF (IDEN.LT.1.OR.MES.LT.1
     1  .OR.(MAG.NE.'Y'.AND.(IDEN.GT.31.OR.MES.GT.12))
     2  .OR.IGOD.LT.1867.OR.IGOD.GT.2034) THEN
*                       (number of days INTEGER*2 supports interval 1867-2034)
          CALL ERRMOMENT (CMOM,ERROR)
*              ---------
          JD45  = 0
          ERROR = .TRUE.
        ELSE
*                   write (6,*) 'ig im id jd1945',igod,mes,iden,jd45
*                   write (*,*) 'ig im id jd1945',igod,mes,iden,jd45
          CALL JD1945 (IGOD,MES,IDEN,JD45)
*              ------  ------------> <---
*                   write (*,*) 'After JD1945   jd45=',jd45
        END IF
        TIM = JD45 * 86400 000.d0 + IVREM
*                   write (*,*) 'After JD1945   jd45=',jd45
      ELSE
        CALL ERRMOMENT (CMOM,ERROR)
*            ---------
        JD45  = 0
        IDEN  = -1000
        ERROR = .TRUE.
      END IF
      RETURN
      END
