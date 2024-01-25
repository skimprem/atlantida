      SUBROUTINE WRDATTIM (PRGNAM,LP)
*     ===================
* If LP<0  "blanks" instead of "tildas"
* Writes PRGNAM and current date and time to file LP
      Implicit none
      INTEGER*4    LP,  LPR, L 
      CHARACTER*24 PRGNAM
      CHARACTER*20 LINE
      CHARACTER*40 FMTOUT/"(/Ann,1X,mm('~'),1X,2(A4,1X),A2,':',A2/)"/
*                          123456789 123456789 123456789 1234567890
      LPR = iabs(LP)
      FMTOUT(14:14) = '~'
      IF (LP.GT.0)  FMTOUT(14:14) = ' '
      L = len_trim(PRGNAM)
      L = max0(L,1)
      WRITE (FMTOUT(4:5),  "(I2)")  L
      WRITE (FMTOUT(10:11),"(I2)")  60-L
      call date_and_time (LINE(1:8),LINE(11:20))
      WRITE (LPR,FMTOUT)  PRGNAM,  
     1            LINE(1:4),LINE(5:8),LINE(11:12),LINE(13:14)
      RETURN
      END
     