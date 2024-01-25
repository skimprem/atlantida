      SUBROUTINE PUNCOO (PUNKT,SIR,DOL,HEIGHT,
*     =================
     1                   NAMES,PARMS,EDITLI,ZAGLAV,LINE)
* Menu for: Station, Latitude, Longitude, Height
*           (called from Mari, Maria, Eterna, Eternast, Prilet)

      USE MSFLIB
      Implicit none
      INTEGER*2     IOLDCOLOR, k12/12/, IPOPIT, LIMPOPIT/8/, J, L, LS
      INTEGER*4     IDUMMY4, IERR, M, MLST/33/,
     1              L0/0/, L4/4/, L16/16/, L32/32/
      REAL*8        SIR, DOL
      REAL*4        HEIGHT
      CHARACTER*16  WANTED
      CHARACTER*12  PUNKT
      CHARACTER*48  FILNAM/'COORDINS.lst'/    ! to open COORDINS.LST
      CHARACTER*24  HLPNAM/'COORDINS'/        ! to call COORDINS.MHT
      CHARACTER*62  LINE,  LINLST
      CHARACTER*26  ONCEMORE/'ERROR: Once more please'/
      CHARACTER*(*) NAMES, PARMS
      CHARACTER*78  ZAGLAV
      LOGICAL*4     EDITLI(12), ERROR, FOUND, EXIS, OPENLI
*                                     pause 'Puncoo-enter'
      ZAGLAV = 'STATION  DESCRIPTION'
      WRITE (NAMES,"(4A16)") 'STATION','LATITUDE','LONGITUDE','HEIGHT'
      ERROR  = .FALSE.
      EDITLI = .TRUE.
      DO IPOPIT=1,LIMPOPIT
*                                   write (*,*) ipopit,'  punkt=',punkt
        IF (.NOT.ERROR)  LINE = ' '
        OPENLI = .FALSE.
        ERROR  = .FALSE.
        FOUND  = .FALSE.
        WRITE (PARMS,136)  PUNKT,SIR,DOL,HEIGHT
  136   FORMAT (A12,4X, 2(F12.5,4X), F7.0)
        CALL GETPARMS (L4,ZAGLAV,NAMES,PARMS,EDITLI,LINE,HLPNAM,L0)
*            --------
        IF (PARMS(1:16).EQ.' ') THEN
          LINE = 'Missing Station Name'
          CYCLE
        END IF
        CALL CAPLET (L16,PARMS)
*            ------
        L = index(PARMS,'?')
*                                     write (*,*) 'place "?"=',l
        IF (L.GT.0) THEN
          PARMS(L:L) = ' '
          IF (.NOT.OPENLI) THEN
            M = -MLST
*                                    write(*,*) 'in PUNCOO'
*                                    write (*,*) 'm',m
            CALL HELP (FILNAM,M)
*                ----
          END IF
*                                    write(*,*) 'AGAIN in PUNCOO'
*                                    write(*,*) 'm',m,'     mlst=',mlst
*                                    write(*,*) 'filnam=',filnam
*                                    inquire (unit=mlst,opened=openli)
*                                    write(*,*) 'openli=',openli
          IF (M.EQ.0) THEN
            OPENLI = .TRUE.
*           OPEN (MLST,FILE=FULLNAME,ACTION='READ')
*           ----
            REWIND (MLST)
*           ------
            WANTED = PARMS(1:16)
            WANTED = adjustl(WANTED)
            LS = len_trim(WANTED)
*                          write (*,*) 'punkt=',punkt
*                          write (*,*) 'wanted=',wanted,'     ls=',ls
*                          pause
            IOLDCOLOR = settextcolor (k12)          ! color for diagnostics
            CALL CAPLET (L16,WANTED)
*                ------
            DO  J=1,1000
              READ (MLST,"(A62)",END=200)  LINLST
*                                   if (j.le.4) write (*,*) linlst
              CALL CAPLET (L32,LINLST(1:32))
*                  ------
*                                   if (j.le.4) write (*,*) linlst
              L = index(LINLST(1:32),WANTED(1:LS))
*                                   write (*,*) 'l>0 (found)',l
*                                   if (mod(j,10).eq.0) pause
              IF (L.GT.0) THEN
                READ (LINLST(33:62),"(3F10.5)",IOSTAT=IERR)
     1                                SIR,DOL,HEIGHT
              IF (IERR.GT.0) THEN
                WRITE (WANTED,"('  Line',I5)")  J
                IDUMMY4 = messageboxqq(LINLST//' 'C,
     1           'Error:  COORDINS.LST'//WANTED//' 'C,
     2            MB$OKCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONEXCLAMATION)
                  IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
*                                                   --------
                CYCLE
              END IF
              FOUND = .TRUE.
              PUNKT = LINLST(L:L+15)
              EXIT
              END IF
            END DO
  200       IF (.NOT.FOUND) THEN
              IDUMMY4 = messageboxqq ('Missing station: '//WANTED//' 'C,
     1             'File COORDINS.LST'//' 'C,
     2              MB$OKCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONEXCLAMATION)
              IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
            END IF                            ! --------
            CYCLE
          END IF
        END IF

        CALL ADDPOINT (L16,PARMS(17:32))
        CALL ADDPOINT (L16,PARMS(33:48))
        CALL ADDPOINT (L16,PARMS(49:64))
*            --------
        READ (PARMS,136,IOSTAT=IERR)  PUNKT,SIR,DOL,HEIGHT
        IF (IERR.GT.0) THEN
          ERROR = .TRUE.
          LINE  = ONCEMORE
          CYCLE
        END IF
        IF (dabs(SIR).GT.90.d0) THEN
          ERROR = .TRUE.
          LINE  = "Invalid  LATITUDE"
          CYCLE
        END IF
        IF (dabs(DOL).GT.180.d0) THEN
          ERROR = .TRUE.
          LINE  = "Invalid  LONGITUDE"
          CYCLE
        END IF
        IF (.NOT.ERROR)  EXIT
      END DO

      IOLDCOLOR = settextcolor (IOLDCOLOR)
*                                           pause 'Puncoo-return'
      INQUIRE (UNIT=MLST,OPENED=EXIS)
*     -------
      IF (EXIS) THEN
        CLOSE (MLST)
*       -----
        OPENLI = .FALSE.
      END IF
      RETURN
      END
