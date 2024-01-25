      SUBROUTINE OPWINDOW (PRGNAM)
*     ===================  ---->
* RWPERP - Number of rows per a pixel (for counters and cursor position)
      USE MSFLIB
      USE MSFNLS
      Implicit none
      INTEGER*4     IDUMMY4, C0/#000000/, C15/#FFFFFF/
      LOGICAL*4     DUMMYLOG/.FALSE./
      CHARACTER*(*) PRGNAM
      INTEGER*2     IDUMMY2, k0/0/

*     TYPE (fontinfo) FI
*       INTEGER(2)    type      ! 1 = truetype, 0 = bit map
*       INTEGER(2)    ascent    ! Pixel distance from top to baseline
*       INTEGER(2)    pixwidth  ! Character width in pixels, 0=prop
*       INTEGER(2)    pixheight ! Character height in pixels
*       INTEGER(2)    avgwidth  ! Average character width in pixels
*       CHARACTER(32) facename  ! Font name
*     END TYPE fontinfo

      TYPE (qwinfo) QWI
*       INTEGER(2)  TYPE   ! request type (controls  SETWSIZEQQ)
*       INTEGER(2)  X      ! x physical coordinate for upper left
*       INTEGER(2)  Y      ! y physical coordinate for upper left
*       INTEGER(2)  H      ! window height
*       INTEGER(2)  W      ! window width
*               The position and dimensions of child windows are expressed 
*               in units of character height and width. The position and 
*               dimensions of the frame window are expressed in screen pixels.
*     END TYPE QWINFO

*     TYPE (rccoord) CURPOS
*       INTEGER(2) row            ! Row coordinate    (1, 2...)
*       INTEGER(2) col            ! Column coordinate (1, 2...)
*     END TYPE rccoord

      TYPE (windowconfig) WC
*       INTEGER(2) numxpixels  ! Number of pixels on x-axis
*       INTEGER(2) numypixels  ! Number of pixels on y-axis
*       INTEGER(2) numtextcols ! Number of text columns available
*       INTEGER(2) numtextrows ! Number of text rows    available
*       INTEGER(2) numcolors   ! Number of color indexes
*       INTEGER(4) fontsize    ! Size of default font.
                               ! Set to QWIN$EXTENDFONT
                               ! when using multibyte characters,
                               ! in which case extendfontsize sets the font size.
*       CHARACTER(80) title    ! window title, a C string
*       INTEGER(2) bitsperpixel! number of bits per pixel
*                                          The next three parameters support
*                                      multibyte character sets (Japanese,..)
*       CHARACTER(32) extendfontname ! any non-proportionally spaced font
                                     ! available on the system
*       INTEGER(4) extendfontsize    ! takes same values as fontsize, but used
                                     ! for multibyte character sets when
                                     ! fontsize is set to QWIN$EXTENDFONT
*       INTEGER(4) extendfontattributes  ! font attributes such as bold and
                                         ! italic for multibyte character sets
*     END TYPE windowconfig

*     WC.NUMXPIXELS  = 1024        ! 1152
*     WC.NUMYPIXELS  = 700         !  864
      WC.NUMXPIXELS  = -1
      WC.NUMYPIXELS  = -1
      WC.FONTSIZE    = #000C0012   ! #00A0018
      WC.NUMTEXTCOLS = 120         ! -1
      WC.NUMTEXTROWS = 40          ! -1
      WC.TITLE       = PRGNAM
      WC.EXTENDFONTNAME = 'Courier'

      DUMMYLOG = setwindowconfig (WC)
*                     write (*,*) 'dummylog=',dummylog
      IF (.NOT.DUMMYLOG)  DUMMYLOG = setwindowconfig (WC)
*                     write (*,*) 'dummylog=',dummylog
      IF (.NOT.DUMMYLOG)  STOP 'Window was not set'
*                     write (*,*) 'dummylog=',dummylog

      IDUMMY4 = getwsizeqq (QWIN$FRAMEWINDOW,QWIN$SIZEMAX,QWI)
*         First parameter (Input Int*4), specifies the window unit.
*     Unit numbers 0, 5 and 6 refer to the default startup window
*     only if you have not explicitly opened them with the OPEN.
*     To access information about the frame window (as opposed to
*     a child window), set unit to the symbolic constant QWIN$FRAMEWINDOW.
*         Second parameter (Input,Int*4) specifies what information is
*     obtained. The following symbolic constants are available:
*     QWIN$SIZEMAX    Get information about the maximum window size.
*     QWIN$SIZECURR     "      "        "   the current    "    "
*         Third parameter (Output, TYPE QWINFO).
      QWI.type = QWIN$MAX
      IDUMMY4  = setwsizeqq (QWIN$FRAMEWINDOW,QWI)
*         First parameter (Input, INTEGER(4)). Specifies the window unit.
*     Unit numbers 0, 5, and 6 refer to the default startup window
*     only if the program does not explicitly open them with the OPEN statement.
*     To set the size of the frame window (as opposed to a child window),
*     set unit to the symbolic constant QWIN$FRAMEWINDOW.

      IDUMMY2 = initializefonts ()
      IDUMMY2 = setfont ("t'Courier'h18w10")
      IF (IDUMMY2.LT.0)  IDUMMY2  = setfont ("et'Lucida Console'h18")

      call clearscreen ($GCLEARSCREEN)
      call setviewport (k0,k0,WC.numxpixels,WC.numypixels)

      IDUMMY4 = setcolorrgb (C15)
      IDUMMY2 = rectangle ($GFILLINTERIOR,
     1                     k0,k0,WC.numxpixels,WC.numypixels)
      IDUMMY4 = setcolorrgb (C0)
      IDUMMY4 = settextcolorrgb (C0)
      IDUMMY4 = setbkcolorrgb (C15)
	
*     DUMMYLOG = setwindowmenuqq(3)
      RETURN
      END
