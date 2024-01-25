      CHARACTER*(*) FUNCTION FNAME12 (IUNIT,FNAMEFULL,LENPATH)
*                   ================  --------------> <------
* Extraction of short name from full FNAMEFULL opened before (with Browser)
* If IUNIT=0, FNAMEFULL from arguments
*     else    FNAMEFULL is file that was opened with IUNIT (сомневаюсь)     

      USE MSFLIB
      Implicit none
      INTEGER*2     M
      INTEGER*4     IUNIT, LENPATH
      CHARACTER*260 FNAMEFULL
      LOGICAL*4     TRU/.TRUE./

      IF (IUNIT.GE.0) THEN
        FNAMEFULL = ' '      
        INQUIRE (UNIT=IUNIT,NAME=FNAMEFULL)
      END IF

      DO  M=260,1,-1
        IF (FNAMEFULL(M:M).EQ.'\'.OR.FNAMEFULL(M:M).EQ.':') THEN
          FNAME12 = FNAMEFULL(M+1:)
          LENPATH = M
          EXIT
        END IF
        IF (M.EQ.1) THEN
          IF (index(FNAMEFULL,'.',TRU).GT.0) THEN
            FNAME12   = FNAMEFULL
            LENPATH   = 1
            FNAMEFULL = ' '
          ELSE
**            call setmessageqq ('Invalid Filename.', QWIN$MSG_TERM)
          END IF
        END IF
      END DO

      RETURN
      END
