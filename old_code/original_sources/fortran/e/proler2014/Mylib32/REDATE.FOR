      SUBROUTINE REDATE (ITY,ITM,ITD,ITH)
*     =================
* REDUCTION OF DATE WHEN  HOUR > 24   (Like Wenzel's ETERNA)

* ITY, ITM, ITD, ITH - FULL YEAR (AS 1988), MONTH, DAY, HOUR
* ANY OF PARAMETERS MAY BE CHANGED BY THIS SUBROUTINE

* When input ITD=nnnnn (but less then 32000) - day number since
* 01/ITM of the year ITY, full day will be in output. For example, if
*         CALL REDATE (1946, 1, 19784, 0),
* where nnn=1 for Jan. 01 1946, true date March 01 2000 will be at return

      Implicit none
      INTEGER*2    ITY, ITM, ITD, ITH, KDM, KAS, J, ID(12,0:1)
      INTEGER*4    L0/0/, L45/45/
      CHARACTER*45 DIAGN/'Year<1880. Integer Overflow?'/
*     SAVE         ID
      DATA         ID/31,28,31,30,31,30,31,31,30,31,30,31,
     1                31,29,31,30,31,30,31,31,30,31,30,31/

      DO  WHILE (ITH.LT.0)
        ITH = ITH + 24
        ITD = ITD - 1
      END DO

      DO  WHILE (ITH.GT.23)
        ITH = ITH - 24
        ITD = ITD + 1
      END DO

      DO  WHILE (ITD.LE.0)
        KAS = mod((ITY+(ITM+33)/12),4)/3
        ITD = ITD + 365 + KAS
        ITY = ITY - 1
        IF (ITY.LE.1880)  CALL STOP666 (L45,DIAGN,L0)
      END DO             !     -------     

      DO  J=1,32 000
        KAS = mod(ITY+3,4)/3
        IF (ITY.EQ.1900)  KAS = 0
        KDM = ID(ITM,KAS)
        IF (ITD.LE.KDM)  EXIT
        ITD = ITD - KDM
        ITM = ITM + 1
        IF (ITM.EQ.13) THEN
          ITM = 1
          ITY = ITY + 1
          KAS = mod(ITY+3,4)/3
        END IF
      END DO

      RETURN
      END
