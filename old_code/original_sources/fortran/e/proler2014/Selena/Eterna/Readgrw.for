      SUBROUTINE READGRWOPIS (FILNAM,MAXGR,NGR,LINE,MGRW,MOUT)
*     ======================  -----------> <--  rab -------->	
* READING COMMENTS FROM GRW-FILE AND NUMBER OF WAVES (WAVE GROUPS)
      Implicit none
      INTEGER*4    MAXGR, NGR, MGRW, MOUT,
     1             JL/0/, LOUT, IERR, L1/1/, LMIN1/-1/, L47/47/
      CHARACTER*48 FILNAM
      CHARACTER*70 LINE
      CHARACTER*5  CHERR/'ERROR'/, CHEOF/'-EOF-'/
      
      LOUT = iabs(MOUT)
      LINE = ' '
      IF (MOUT.GT.0)  WRITE (MOUT,*) ' '
      DO
        JL = JL + 1
        READ (MGRW,"(A70)",IOSTAT=IERR)  LINE
	
**        IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
*                             --------
        IF (LINE(1:4).EQ.'C***'.OR.LINE(1:4).EQ.'Ñ***')  EXIT  ! lat/rus
        IF (MOUT.GT.0)  WRITE (LOUT,"(A70)")  LINE
        CALL CAPLET (L1,LINE)
*            ------
      END DO

      JL = JL + 1
      READ (MGRW,"(A5)",IOSTAT=IERR)  LINE
**      IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,JL)
*                           --------
*                           write (6,*) 'jl',jl,'|',line
      READ (LINE,"(I5)",IOSTAT=IERR)  NGR
**      IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILNAM,JL)
*                          --------
**      IF (NGR.GT.MAXGR) THEN
**        WRITE (LINE,"('Number of wave groups exceeds',I6)")  MAXGR
**        CALL STOP666 (L47,LINE,LOUT)
*            -------
**      END IF
      RETURN
      END
