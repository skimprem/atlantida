      SUBROUTINE CLEADOWN (IYC)
*     ===================
* Cleaning screen from IYC downward (if IYC=2, cleaning upper half of screen) 
      USE MSFLIB
      Implicit none
      TYPE (qwinfo) QWI
      INTEGER*2 IYC,  IDUMMY2, k0/0/, k2/2/, IY
      INTEGER*4 IDUMMY4, IOLDCOLOR, IOLDBACK

      IOLDBACK  = getbkcolorrgb ()
      IOLDCOLOR = setcolorrgb (IOLDBACK)
      IDUMMY4   = getwsizeqq  (QWIN$FRAMEWINDOW,QWIN$SIZECURR,QWI)
      IY = qwi.h
      IF (IYC.EQ.k2)  IY = IY/k2
      IDUMMY2   = rectangle   ($GFILLINTERIOR,k0,IYC,qwi.w,IY)
      IDUMMY4   = setcolorrgb (IOLDCOLOR)
      RETURN
      END