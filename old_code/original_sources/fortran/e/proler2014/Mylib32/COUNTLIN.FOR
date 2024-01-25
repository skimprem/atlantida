      SUBROUTINE COUNTLIN (IYC,NLINE,M1)
*     ===================  --> <---- ->
* Determination of NLINE , number of lines in input file M1
      USE MSFLIB
      Implicit none
      TYPE (xycoord) XY
      INTEGER*2    IYC,  IYCU, IYCB, IXCL/200/, k20/20/
      INTEGER*4    NLINE, M1,  IERR
      CHARACTER*34 TEXT/'Counting number of input lines...'/

**      call moveto (IXCL,IYC,XY)
**      call outgtext (TEXT)
      IYCU  = IYC  + k20
      IYCB  = IYCU + k20
      NLINE = 0
      DO
        READ (M1,"(A)",IOSTAT=IERR)
        IF (IERR.LT.0)  EXIT
        NLINE = NLINE + 1
        IF (mod(NLINE,1000).EQ.0)  CALL WRNUMBER (NLINE,IXCL,IYCU,IYCB)
*                                       --------
      END DO
      REWIND (M1)
      CALL WRNUMBER (NLINE,IXCL,IYCU,IYCB)
*          --------
      RETURN
      END
