      SUBROUTINE CMOMJDAY (CMOM,DJ,LP)
*     ===================  ---> <- ->
* Moment CMOM ----> Julian day DJ
      Implicit none
      INTEGER*4    LP,  L53/53/
      REAL*8       DJ, TH, TM, TS
      CHARACTER*21 CMOM
      INTEGER*2    IGOD, MONTH, IV, IDEN, 
     1             KDM(12)/0,31,59,90,120,151,181,212,243,273,304,334/
      CHARACTER*64 LINE

      READ (CMOM,"(I4,1X,2I2,1X,2F2.0,1X,F5.2)")
     1             IGOD,MONTH,IDEN,TH,TM,TS
*                           write (*,*) '     cmom=',cmom
*                            write (*,*) '[ig...min',
*    1                                   igod,month,iden,th,tm,ts
      IF (MONTH.GE.1.AND.MONTH.LE.12) THEN
        IV = 0
        IF (mod(IGOD,4).EQ.0.AND.MONTH.GT.2)  IV = 1
        IGOD = IGOD - 1900
        DJ = 2415019.5d0 + ((TS/60.d0 + TM)/60.d0 + TH) /24.d0
     1     + (365*IGOD + KDM(MONTH) + IDEN + (IGOD-1)/4 + IV)
      ELSE
        WRITE (LINE,"('CMOMJDAY: - Invalid Month in ',A12)")  CMOM
**        CALL STOP666 (L53,LINE,LP)
*            -------
      END IF
      RETURN
      END
