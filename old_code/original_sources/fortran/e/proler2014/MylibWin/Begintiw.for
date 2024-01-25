      SUBROUTINE BEGINTIT (TITUL,ZAGLAV,ICWR1,ICWR2,NTEXT,TEXT,IYC,IFH,
*     ===================
     1                     ARGUM)
*                          <----
      USE MSFLIB
      Implicit none
      INTEGER*2    IYC, IFH, IH, IM, IS, ID, IDUMMY2,
     1             IXCLIK/250/, IYCLIK/360/, IXLHLP/580/, IYUHLP/373/,
     2             k2/2/, k9/9/, k82/82/, k84/84/
      INTEGER*4    ICWR1, ICWR2, NTEXT,  IDUMMY4,
     1             C0/0/, C2/#7F00/, C10/#FF00/, C12/#FF/, C15/#FFFFFF/,
     2             L30/30/, L78/78/
      CHARACTER*78 ZAGLAV, TEXT(NTEXT)
      CHARACTER*32 TITUL
      CHARACTER*48 ARGUM
      CHARACTER*30 CLICK/'Click any place to continue or'/
      CHARACTER*2  CBA/'BA'/
      CHARACTER*4  CHELP/'HELP'/
      LOGICAL*4    TRU/.TRUE./
      TYPE (xycoord) XY

      IDUMMY4 = focusqq(0)
      IDUMMY2 = setfont ("et'Arial'h36")
      IDUMMY4 = setcolorrgb (C0)
      call moveto (k84,IYC+k2,XY)
      call outgtext (TITUL)
      IDUMMY4 = setcolorrgb (C10)
      call moveto (k82,IYC,XY)
      call outgtext (TITUL)
      WRITE (TITUL,"('t''Lucida Console''h',I2.2)")  IFH
      IDUMMY2 = setfont (TITUL)
      IF (IDUMMY2.LT.0) THEN
        WRITE (TITUL,"('et''Courier''h',I2.2)")  IFH
        IDUMMY2 = setfont (TITUL)
      END IF

      IDUMMY4 = setcolorrgb (C2)
      IYC = 25
      CALL WRGTXT (k82,IYC,IFH,L78,ZAGLAV)
*          ------
      IF (ICWR1.NE.0.OR.ICWR2.NE.0)  CALL CWR (CBA,ICWR1,ICWR2)
*                                         ---
      call gettim (IH,IM,IS,ID)

      IF (IS.LT.3)  CALL MUSKAPIT ()
*                        --------
      IF (NTEXT.GT.0) THEN
        IYC = 120
        DO  ID=1,NTEXT
          IYC = IYC + 10
          CALL WRGTXT (k9,IYC,IFH,L78,TEXT(ID))
*              ------
        END DO
      END IF

      IDUMMY4 = setcolorrgb (C12)
      CALL WRGTXT (IXCLIK,IYCLIK,IFH,L30,CLICK)
*          ------
      CALL HELPBUTT (IXLHLP,IYUHLP,CHELP,ARGUM,TRU)
*          --------  ---------------------------->
      IDUMMY4 = setcolorrgb (C0)
      IDUMMY4 = settextcolorrgb (C2)
      IDUMMY4 = setbkcolorrgb (C15)
      call clearscreen ($GCLEARSCREEN)
      IDUMMY2  = setfont ("et'Courier'h18")
*     IDUMMY4 = NLSSetLocale ("Russian","Russia",1251)
* (This statement did not make Russian letter but
*  INCREASES font above graph of RISWIN !!!)
*                write (titul,"(' idummy4=',i15)") idummy4
*                iyc = 300
*             call wrgtxt (k82,iyc,ifh,L30,titul)
      IYC = 0
      RETURN
      END

      SUBROUTINE HELPBUTT (IXL,IYU,TEXT,ARGUM,UNDERL)
*     ===================
* TEXT ("HELP" as a rule) in rectangle - to click on it;
* if click misses the rectangle - RETURN with no action
*
      USE MSFLIB
	Implicit none
      TYPE (xycoord) XY
      INTEGER*4      LX, LY, KEYSTATE,  IDUMMY4, C1/#A0 00 00/, L0/0/
      INTEGER*2      IXL, IYU,  IXR, IYB, J, IX, IY, k40/40/
      CHARACTER*(*)  TEXT, ARGUM
      LOGICAL*4      UNDERL
	INTEGER*2      status

      IXR = IXL + 80
      IYB = IYU + 30
      IDUMMY4 = setcolorrgb (C1)
      J       = getgtextextent (TEXT)
      IX = IXL + k40 - J/2
      IY = IYU + 5
      call moveto (IX,IY,XY)
      call outgtext (TEXT)
      IF (UNDERL) THEN
         IXR = IXL + 20
        IYB = IYU + 22
        call moveto (IXR,IYB,XY)
        IXR = IXR + J
*        call lineto (IXR,IYB)	
	  status = lineto(IXR,IYB)
	

      END IF
      IXR = IXL + 80
      IYB = IYU + 30
**     DO
**        IDUMMY4 = waitonmouseevent (MOUSE$LBUTTONUP,KEYSTATE,LX,LY)
**        IF (LX.LT.IXL.OR.LX.GT.IXR.OR.LY.LT.IYU.OR.LY.GT.IYB)  EXIT
**        ARGUM = ' '
**        CALL HELP (ARGUM,L0)
*            ----
**      END DO

      RETURN
      END
