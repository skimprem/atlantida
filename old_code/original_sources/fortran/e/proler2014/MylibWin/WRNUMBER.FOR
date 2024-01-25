      SUBROUTINE WRNUMBER (N,IXCL,IYCU,IYCB)
*     ====================
* WRITING INTEGER N TO SCREEN WITH BLANK AFTER THOUSANSDS IF N > 9999 (for COUNTER etc)
      USE MSFLIB
      Implicit none
      TYPE (xycoord) XY
      INTEGER*2    IYCU, IYCB, IDUMMY2, IXCL, IXCR, k200/200/
      INTEGER*4    N, IOLDCOLOR, C15/#FF FF FF/, IDUMMY4
      CHARACTER*12 CNLINE

      WRITE (CNLINE,"(I12)")  N
      IF (CNLINE(8:8).NE.' ')  WRITE (CNLINE(1:9),"(A8)") CNLINE(2:9)
      call moveto (IXCL,IYCU,XY)
      IOLDCOLOR = setcolorrgb (C15)        ! Затереть предыдущее
      IXCR      = IXCL + k200
      IDUMMY2   = rectangle ($GFILLINTERIOR,IXCL,IYCU,IXCR,IYCB)
      IDUMMY4   = setcolorrgb (IOLDCOLOR)
      call outgtext (CNLINE)
      RETURN
      END
