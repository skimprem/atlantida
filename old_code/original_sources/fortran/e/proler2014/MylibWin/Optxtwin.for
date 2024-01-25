      SUBROUTINE OPTXTWIN (ZAGLAV,NOM)
*     ===================
*              ------ Opening child window for graph ------
      USE MSFLIB
      USE MSFNLS
      Implicit none
      TYPE (Windowconfig) WC
      TYPE (qwinfo) QWI    ! 5 * Int*2 :
*           QWINFO.TYPE    ! request type
*           QWINFO X       ! x coordinate for upper left
*           QWINFO Y       ! y coordinate for upper left
*           QWINFO H       ! window height
*           QWINFO W       ! window width
      INTEGER*4    NOM,  IDUMMY4, C0/#000000/, BACKCOLOR/#FFFFE7/
      INTEGER*2    k1/1/, k84/84/, k200/200/, IDUMMY2
      LOGICAL*4    DUMLOG
      CHARACTER*20 ZAGLAV
*      character(50) cntry, lang
*      integer(4)    code

*     INQUIRE (NOM,OPENED=EXIS)
*     IF (EXIS)  CLOSE (NOM,STATUS='DELETE')
*     CLOSE (NOM,STATUS='DELETE')
      CLOSE (NOM)
*     -----                                nom=106 OK
      OPEN  (NOM,FILE='USER',TITLE=ZAGLAV)
*     ----
      IDUMMY4 = getwsizeqq (NOM,QWIN$SIZEMAX,QWI)
      qwi.type= QWIN$MAX
      qwi.x   = 20
      qwi.y   = 2
      IDUMMY4 = setwsizeqq (NOM,QWI)

      WC.NUMYPIXELS  = -1
      WC.NUMTEXTROWS = -1
      DUMLOG  = setwindowconfig (WC)
      IDUMMY4 = setcolorrgb (BACKCOLOR)
      IDUMMY2 = rectangle
     1               ($GFILLINTERIOR,k1,k1,WC.numxpixels,WC.numypixels)
      call      settextwindow (k1,k1,k84,k200)

      IDUMMY2 = initializefonts ()
*                   write (100,*) 'after INITIALIZE',idummy2
      IDUMMY2 = setfont ("t'Lucida Console'h18w10")
      IF (IDUMMY2.LT.0)  IDUMMY2 = setfont ("ebft'Arial Cyr'h18")

* Cyrillic O.K.: MyslC, BalticaC, CourierC, PragmaticaC, ...
*                All - without NLS... and just under Latin letters in Char.Map

      IDUMMY4 = NLSSetEnvironmentCodepage
     1    (1251,NLS$ConsoleEnvironmentCodepage)
*                               write (*,*) idummy4

* NLS$ErrorNoConsole There is no console associated with the given application;
*                    therefore operations with the console codepage are not possible
**      IDUMMY4 = NLSSetLocale ("Russian","Russia",1251)
	IDUMMY4 = NLSSetLocale ("English", "United States")
      IDUMMY4 = focusqq (NOM)
      IDUMMY4 = setactiveqq (NOM)
      IDUMMY4 = settextcolorrgb(C0)
      IDUMMY4 = setbkcolorrgb  (BACKCOLOR)
*     call clearscreen ($GCLEARSCREEN)
      call clearscreen ($GWINDOW)
	
*     call NLSGetLocale (lang, cntry, idummy4)    ! get all three
*          ------------
*     write (*,*) 'country=',cntry,'   language=',lang,'  code',idummy4
      RETURN
      END
