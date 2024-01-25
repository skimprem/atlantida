      SUBROUTINE SARDINIT (IXC,IYC,IYS1,IXSIZE,IYSIZE,NUX,NUY,SARDTEXT,
*     ===================  ------------------------------------------>
     1                     KOLORIND,KOLOR,YPERONEI,XPERONEJ)
*                          -------> <----------------------
* At return (when NUX=0)  IYC=IYC+IYS1 and YPERONEI=0. 
* As a rule KOLORIND:  11 - Input, 10 - Output, 8 - Computation
      USE MSFLIB
      Implicit none
      INTEGER*2    IXC, IYC, IYS1, IXSIZE, IYSIZE,
     1             IXR, IYB, IDUMMY2
      INTEGER*4    NUX, NUY, KOLORIND, KOLOR,  IDUMMY4,   
     1             C0/0/, C15, MYKOLORS	! Function MYKOLORS is in WRGSTRIP.For
      CHARACTER*48 SARDTEXT
      REAL*4       YPERONEI, XPERONEJ
      TYPE (xycoord) XY

      KOLOR = MYKOLORS(KOLORIND)
      C0    = MYKOLORS(0)
      C15   = MYKOLORS(15)
      IDUMMY4 = setbkcolorrgb (C15)
      IF (NUX.EQ.0) THEN
        call moveto (IXC,IYC,XY)
        IDUMMY4 = setcolorrgb (C0)
        call outgtext (SARDTEXT)
        IYC = IYC + IYS1
      END IF

      IXR = IXC + IXSIZE
      IYB = IYC + IYSIZE
      YPERONEI = 0.
      IF (NUX.NE.0)  YPERONEI = real(IYSIZE) / NUX
      XPERONEJ = real(IXSIZE) / NUY
      IDUMMY4 = setcolorrgb (C0)
      IDUMMY2 = rectangle ($GBORDER,IXC,IYC,IXR,IYB)
      RETURN
      END

      SUBROUTINE SARDELKA (IXC,IYC,IXSIZE,IYSIZE,KOLOR,
*     ===================
     1                     YPERONEI,XPERONEJ,I,J)
      USE MSFLIB
      Implicit none
      INTEGER*2   IXC, IYC, IXSIZE, IYSIZE,
     1            IXR, IXL, IYU, IYB, IXPC, IYPC, IDUMMY2,
     2            k1/1/, k3/3/, k20/20/, k60/60/
      INTEGER*4   KOLOR, I, J,  IOLDCOLOR, IDUMMY4, II, 
     1            C2/#007F00/, C15/#FF FF FF/
      REAL*4      YPERONEI, XPERONEJ
      CHARACTER*6 PCOUNTER
      TYPE (xycoord) XY

      IXL = IXC + k1
      IXR = IXC + IXSIZE - k1
      IYU = IYC + k1
      IYB = IYC + IYSIZE - k1
      IOLDCOLOR = setcolorrgb (KOLOR)
      IF (YPERONEI.GT.0.) THEN
        IYU     = IYB - YPERONEI*(I-1)
        IYU     = max (IYU, IYC+k1)
        IDUMMY2 = rectangle ($GFILLINTERIOR,IXL,IYU,IXR,IYB)
        IXPC    = IXR + k3
        IYPC    = IYC + IYSIZE/k3
        IDUMMY4 = setcolorrgb (C15)
        IDUMMY2 = rectangle ($GFILLINTERIOR,IXPC,IYPC,IXPC+k60,IYPC+k20)
        WRITE (PCOUNTER,"(I6)")  I-1
        PCOUNTER = adjustl(PCOUNTER)
        IDUMMY4 = setcolorrgb (C2)
        call moveto (IXPC+k3,IYPC,XY)
        call outgtext (PCOUNTER)
        IYU     = IYB - YPERONEI*I
        IYU     = max (IYU, IYC+k1)
      END IF
      IDUMMY4 = IXL + nint(XPERONEJ*J)
      II      = IXR - 1
      IXR     = min0(IDUMMY4,II)
      IDUMMY4 = setcolorrgb (KOLOR)
      IDUMMY2 = rectangle ($GFILLINTERIOR,IXL,IYU,IXR,IYB)
      IDUMMY4 = setcolorrgb (#000000)
      IDUMMY4 = rectangle ($GFILLINTERIOR, IXR-k1, IYU, IXR+k1, IYU+k1)
      IDUMMY4 = setcolorrgb (IOLDCOLOR)

      RETURN
      END
