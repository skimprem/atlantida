      SUBROUTINE FREQNUMBR (FILGRP,JL,LINE,NW,FREQW,J,
*     ====================  ------------------------>
     1                      CORD,CORF,NAMEGR,
*                           <---------------
     2                      FREQSTA,FREQFIN,NSTA,NFIN,LP)
*                           <------------------------ ->
* Input of Group Frequencies "From - To", CORD, CORF, NAMEGR  (by reading LINE)
* and convertion of Frequencies to Wave Numbers

* MGRP - File .GRP

*|123456789 123456789 123456789 123456789 123456789 1234567890
*|TIDALPARAM=  0.000000  0.600000   1.00000    0.0000 long
*|TIDALPARAM=  0.600001  0.910000   1.07986   -21.834 Q1
*| ...
*|TIDALPARAM=  3.500001  7.000000  40.27826   -176.84 M4M6
      USE MSFLIB
      Implicit none
      CHARACTER*(*) FILGRP
      CHARACTER*60  LINE
      INTEGER*4     NW, LP, J, JL,  IERR, L0/0/, L40/40/, L72/72/
      INTEGER*2     NSTA, NFIN,  IW
      REAL*8        FREQW(NW), CORD, CORF, FREQSTA, FREQFIN  ! ,
*    1              PI12/0.261799387799149436538d0/      ! 2Pi/24=Pi/12
      CHARACTER*6   NAMEGR
      CHARACTER*10  DIAGN/'ERROR in'/
      CHARACTER*5   CHERR/'ERROR'/, CHEOF/'-EOF-'/
      LOGICAL*4     FOUND
      
	READ (LINE,"(11X,4F10.6,1X,A6)",IOSTAT=IERR)
     1                  FREQSTA,FREQFIN,CORD,CORF,NAMEGR
	
	
**      IF (IERR.LT.0)  CALL STOPREAD (CHEOF,FILGRP,J+JL)
**      IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILGRP,J+JL)
*                          --------
      
      IF (FREQFIN.LT.FREQSTA) THEN
        LINE(1:10)  = DIAGN
        LINE(42:60) = '   Freq-2 < Freq-1'
**        CALL STOP666 (L72,LINE,L0)
*            -------
      END IF
*                    write (lp,*)  line

*                    write (lp,*) 'freqsta-nfin',freqsta,freqfin
*     FREQSTA = FREQSTA * PI12        ! ----> radian/hour
*     FREQFIN = FREQFIN * PI12
*                    write (lp,*) '          ',freqsta,freqfin
      FOUND = .FALSE.
      DO  IW=1,NW
	  IF (FREQSTA.LE.FREQW(IW)) THEN
          FOUND = .TRUE.
          NSTA  = IW
          EXIT
        END IF
      END DO
      IF (.NOT.FOUND) THEN
        LINE = 'Invalid frequency '//LINE(12:21)
**        CALL STOP666 (L40,LINE,LP)
*            -------
      END IF

*                    write (lp,*) 'freqfin',freqfin
      FOUND = .FALSE.
      DO  IW=NSTA,NW
*                    write (lp,*) 'freqw(iw)',iw,freqw(iw)
        IF (FREQFIN.LT.FREQW(IW)) THEN
          FOUND = .TRUE.
          NFIN  = IW - 1
          EXIT
        END IF
      END DO
      IF (.NOT.FOUND)  NFIN = NW
*       LINE = 'Invalid frequency '//LINE(22:31)
*       CALL STOP666 (L40,LINE,LP)
*           -------
*     END IF
*                if (iw.le.nw) write (lp,*) 'freqw(iw)',iw,freqw(iw)
*                              write (lp,*) 'nsta nfin',nsta,nfin
*                              if (.not.found)  pause 'debug'
      RETURN
      END
