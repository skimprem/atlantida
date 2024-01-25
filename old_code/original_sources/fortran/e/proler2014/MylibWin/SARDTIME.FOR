      SUBROUTINE SARDTIME (N,IXS1,IYS1,IYC,IXSIZE,IYSIZE,KOLOR,
*     ===================
     1                     YPERONEI,XPERONEJ,
     2                     MOM,MODE,TIMSTA,IXTEXT,IYTIME)
* Output of "SOSISKA" with a counter:

* MODE - Source and text above the "sousadge"
*        'M' Time = MOM/1000. + TIMSTA
*        'T' Time = TIMSTA
*        'R' Real value TIMSTA 
 
      USE MSFLIB
      Implicit none
      TYPE (xycoord) XY
      INTEGER*4    N, MOM,  
     1             IDUMMY4, KOLOR, C2/#007F 00/, C15/#FFFFFF/, L0/0/
      INTEGER*2    IXS1, IYS1, IYC, IXSIZE, IYSIZE,
     1             IXTEXT, IYTIME,  IDUMMY2, k180/180/
      REAL*4       YPERONEI, XPERONEJ
      REAL*8       TIMSTA, TIM
      CHARACTER*1  MODE, MAGNO/'N'/
      CHARACTER*21 CMOM
      CHARACTER*8  DENMES

      CALL SARDELKA (IXS1,IYC,IXSIZE,IYSIZE,KOLOR,
*          --------
     1               YPERONEI,XPERONEJ,L0,N)
      IDUMMY4 = setcolorrgb (C15)
      IDUMMY2 = rectangle ($GFILLINTERIOR,
     1                     IXTEXT,IYTIME,IXTEXT+k180,IYTIME+IYS1-1)
      IDUMMY4 = setcolorrgb(C2)                    ! green (on white)
      call moveto (IXTEXT,IYTIME,XY)

      IF (MODE.EQ.'R') THEN
        WRITE (CMOM,"(F14.4)")  TIMSTA
      ELSE
        IF (MODE.EQ.'M')  TIM = MOM*1000.d0 + TIMSTA
        IF (MODE.EQ.'T')  TIM = TIMSTA
        CALL TIMCH (TIM,MAGNO,CMOM,DENMES)
*            -----
      END IF
      call outgtext (CMOM(1:14))
      RETURN
      END
