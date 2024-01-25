      SUBROUTINE TIMCH (TIM,MAG,CMOM,DENMES)
*     ================  ------> <----------
*  TIME - Time interval, ms since 31.12.1945 00:00:00
*   MAG = 'Y' - must be number 'nnnn' in CMOM instead of 'mmdd'
*     Output:
* CMOM = 'yyyy mmdd hhmm ss.sss'
*         123456789 123456789 1
*  'ss.sss' = ' ' IF NUMBER OF SECONDS IS ZERO.  CMOM = ' ' IF IVREM=0
* DENMES = dd.mm.gg (but if IVREM=0, nothing will be at all)

* IVREM - Time since JD45 begin, ms from begin of JD45 datum ЌЌЌЌ> CMOM
*  JD45 - Day number since January 01 1946
*       = -1 for 30/12 1945
*          0 for 31/12 1945
*          1 for 01/01 1946 etc

      Implicit none
      REAL*8       TIM
      CHARACTER*1  MAG
      CHARACTER*21 CMOM
      CHARACTER*8  DENMES
      INTEGER*4    JD45, IVREM,  IDAY, NMIN, NSEC, NDEC
      INTEGER*2    IY, IM, ID, IH/0/, IGOD, k1/1/

      JD45  = TIM / 86400 000.d0            ! не работает при TIM<0 (до 1945 г.)
      IVREM = TIM - JD45*86400 000.d0
      IF (IVREM.LT.0.d0) THEN
        JD45  = JD45 -1
        IVREM = IVREM + 86 400 000.d0
      END IF
*                                write (*,*) 'jd45 ivrem',jd45,ivrem
      ID = JD45
      IM = 1
      IY = 1946
*                                write (*,"(i40,i3.2,i6)") iy,im,id
      CALL REDATE (IY,IM,ID,IH)
*          ------
*                                write (*,"(i40,i3.2,i6)") iy,im,id
      NMIN = IVREM / 60 000
      NDEC = IVREM - NMIN * 60 000
      NSEC = NDEC / 1000
      NDEC = NDEC - NSEC*1000
      NMIN = NMIN + NMIN/60*40

      WRITE (CMOM,"(I4,1X,2I2.2,1X,I4.4)")  IY,IM,ID,NMIN
*                    4  5   9   10   14
      WRITE (CMOM(16:21),"(I2.2,'.',I3.3)")  NSEC,NDEC
      IF (CMOM(19:21).EQ.'000')  CMOM(19:21) = ' '
      DENMES =' '
      IF (JD45.NE.0.AND.IVREM.NE.0)
     1    DENMES = CMOM(8:9)//'.'//CMOM(6:7)//'.'//CMOM(3:4)

      IF (MAG.EQ.'Y') THEN
        IGOD = IY
        CALL JD1945 (IGOD,k1,k1,IDAY)
*            ------
        IDAY = JD45 - IDAY + 1
        WRITE (CMOM(6:9),"(I4)")  IDAY
      END IF

      RETURN
      END
