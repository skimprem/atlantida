      SUBROUTINE WRGTXT (IXC,IYC,IFH,N,TEXT)
*     =================
      USE MSFLIB
      Implicit none
      TYPE (xycoord) XY
      INTEGER*2      IXC, IYC, IFH
      INTEGER*4      N
      CHARACTER (LEN=N) TEXT

      IYC = IYC + IFH
      call moveto (IXC,IYC,xy)
      call outgtext (TEXT)
      RETURN
      END
