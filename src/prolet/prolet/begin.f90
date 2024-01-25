SUBROUTINE BEGIN (FILNAM,&   !
                  FILINI,&   !
                  grw_filename,&
                  PUNKT,&    !
                  SIROTA,&   !
                  DOLGOT,&   !
                  HEIGHT,&   !
                  OCNOUT,&   !
                  CMOMINIT,& !
                  DLIT,&     !
                  STEP,&     !
                  NRES,&     !
                  MAXGR,&    !
                  NGR,&      !
                  MAXOCN,&   !
                  NWOCN,&    !
                  IYC,&      !
                  FULLPATH,& !
                  LENPATH,&  !
                  MGRW,&     !
                  MOUT,&     !
                  LP,&       !
                  KODSM)     !
   IMPLICIT NONE

   INTERFACE
      FUNCTION SUFFIX (FILNAM,SUFF)
         CHARACTER(LEN=:), ALLOCATABLE :: SUFFIX
         CHARACTER*(*) FILNAM
         CHARACTER*(*) SUFF
      END FUNCTION
   END INTERFACE

   INTEGER(1), INTENT(OUT)     :: KODSM      !
   INTEGER(2), INTENT(OUT)     :: IYC        !
   INTEGER(4), INTENT(OUT)     :: NRES       !
   INTEGER(4), INTENT(IN)      :: MGRW,&     !
                                  MOUT,&     !
                                  LP         !
   INTEGER(4)                  :: MAXGR,&    !
                                  NGR,&      !
                                  MAXOCN,&   !
                                  NWOCN,&    !
                                  LENPATH    !
   REAL(8), INTENT(OUT)        :: SIROTA,&   !
                                  DOLGOT,&   !
                                  DLIT,&     !
                                  STEP       !
   REAL(4)                     :: HEIGHT     !
   CHARACTER(*), INTENT(IN)    :: FILINI,&   !
                                  grw_filename !
   CHARACTER(*), dimension(4)  :: FILNAM     !
   CHARACTER(*), INTENT(INOUT) :: PUNKT,&    !
                                  CMOMINIT   !
   CHARACTER(*), INTENT(OUT)   :: FULLPATH,& !
                                  OCNOUT     !
   INTEGER(4)     :: I
   INTEGER(1)     :: KOD
   INTEGER(2)     :: NECHO = 7,&
                     IPOPIT,&
                     JPOPIT,&
                     LIMPOPIT = 12
   INTEGER(4)     :: INITIM(4),&
                     ITIM(4),&
                     KANAL = 22,&
                     ISTEP,&
                     KSTEP,&
                     IERR,&
                     M,&
                     L2 = 2,&
                     L5 = 5,&
                     L16 = 16,&
                     L70 = 70,&
                     L192 = 192
   CHARACTER(LEN = :), ALLOCATABLE :: VALIDYN,&
                                      WRI,&
                                      CHERR,&
                                      SUFPRN,&
                                      ARGUM,&
                                      IDENT,&
                                      VOPROS,&
                                      ONCEMORE,&
                                    !   LINE,&
                                      ZAGLAV,&
                                      NAMES,&
                                      PARMS
   CHARACTER(70) ::                   LINE 
   CHARACTER(70), ALLOCATABLE, DIMENSION(:) :: ECHO
   LOGICAL(4)     :: EDITLI(12),&
                     EXITLI,&
                     ERROR
   DATA              EDITLI/12*.TRUE./
25 FORMAT ( 4(A48/), A12, F12.5, F12.5, 1X, F6.0/I4, 3(1X,I2.2), 1X, F5.0, 1X, I5, A2, 1X, I1 )
   VALIDYN  = 'YN'
   WRI      = 'WRITE'
   CHERR    = 'ERROR'
   SUFPRN   = '.prn'
   ARGUM    = ' '
   IDENT    = 'BODY Only'
   VOPROS   = 'Configuration File:'
   ONCEMORE = 'ERROR: Once more please'
   ZAGLAV   = 'COMPUTATION OF TIDAL "G" CORRECTION AS IN ETERNA'
   ! ALLOCATE(CHARACTER(LEN=70) :: LINE)
   READ (CMOMINIT, "(I4,2(1X,2I2))") INITIM
   EDITLI(10) = .FALSE.
   ISTEP = INT(STEP)
   OPEN (KANAL, FILE = filini, ACTION = 'READ', STATUS = 'OLD')
   DO I = 1, 4
      READ (KANAL, '(a)') FILNAM(I)
   END DO
   READ (KANAL, *) PUNKT, SIROTA, DOLGOT, HEIGHT
   READ (KANAL, *) INITIM, DLIT, ISTEP, OCNOUT, KOD
   KODSM = KOD
   IF (INITIM(1) .LT. 100)  INITIM(1) = INITIM(1) + 2000 - INITIM(1) / 50 * 100
   ALLOCATE (ECHO(NECHO))
   ECHO = ' '    ! All together
   DO  JPOPIT = 1, LIMPOPIT
      IYC = 10
      ! CALL CLEADOWN (IYC)
      ERROR  = .FALSE.
      EDITLI = .TRUE.
!                  Point NAME and Its Coordinates                 MENU 1.
!          WHAT TO COMPUTE?                                       MENU 2.
      ZAGLAV    = 'MOMENTS. Ouput of OCEAN TIDE'
      EDITLI(4) = .FALSE.
      ALLOCATE(CHARACTER(LEN=192) :: NAMES, PARMS)
      WRITE (NAMES,"(12A16)")&
      'From  yyyy:mm:dd', 'DURATION,  days', 'STEP,  minutes', ' ',&
      'OCEAN Tide',       'MODEL: ???????',  'MASS Correction',&
      'A-ZONE:  Radius',  'A-ZONE:  Points'
      ERROR = .FALSE.
      DO  IPOPIT = 1, LIMPOPIT
         IF (.NOT. ERROR)  LINE = ' '
         ERROR = .FALSE.
         WRITE (PARMS,109)  INITIM, DLIT, ISTEP, OCNOUT
109      FORMAT (BN, I4.4, 3I3.2, 3X, F9.3, 7X, I6, 10X, 16X, A1)
         CALL CAPLET (L192, PARMS)
         CALL ADDPOINT (L16, PARMS(17:32))
         CALL INTERFIX (PARMS(1:16))
         READ (PARMS, 109, IOSTAT = IERR) INITIM, DLIT, ISTEP, OCNOUT
         IF (IERR.GT.0) THEN
            ERROR = .TRUE.
            LINE  = ONCEMORE
            CYCLE
         END IF
         INITIM = IABS(INITIM)  ! All together
         DLIT   = DABS(DLIT)
         ISTEP  = IABS(ISTEP)
         IF (ISTEP .EQ. 0) THEN
            ERROR = .TRUE.
            LINE  = NAMES(113:128)//' =0 replaced by 60'
            ISTEP = 60
            CYCLE
         END IF
         KSTEP     = ISTEP
         IF (KSTEP .GT. 1440) THEN
            KSTEP = KSTEP / 1440 * 1440
         ELSE
            DO WHILE (mod(1440, KSTEP) .NE. 0)
               KSTEP = KSTEP + 1
            END DO
         END IF
         IF (KSTEP .NE. ISTEP) THEN
            ERROR = .TRUE.
            WRITE (LINE, "('STEP',I6,'  replaced by',I6)") ISTEP,KSTEP
            ISTEP = KSTEP
            CYCLE
         END IF
         CALL ABCHECK (OCNOUT, NAMES(65:80), L2, VALIDYN, LINE, ERROR)
         IF (.NOT. ERROR)  EXIT
      END DO
      WRITE (ECHO(1), "('POINT',A36)")         PUNKT
      WRITE (ECHO(2), "('Latitude',F29.5)")    SIROTA
      WRITE (ECHO(3), "('Longitude',F28.5)")   DOLGOT
      WRITE (ECHO(4), "('HEIGHT',F27.1,' m')") HEIGHT
      CALL TIMTILL (INITIM, DLIT, ITIM)
      WRITE (ECHO(5),&
      &"('Duration (yyyy mmdd hh)',I6,1X,2I2.2,I3.2,' -->',&
      &                       I5.4,1X,2I2.2,I3.2)")      INITIM, ITIM
      WRITE (ECHO(6),"('NUMBER of DAYS and STEP',F11.2,I8,' min.')") DLIT, ISTEP
      WRITE (ECHO(7),"('Output: Ocean Loading Tide',A6)") OCNOUT
      DO  M = 1, NECHO
         CALL INS0 (L70, ECHO(M))
         ! CALL WRGTXT (k10,IYC,IFH,L70,ECHO(M))
      END DO
      IF (.NOT. ERROR .AND. EXITLI())  EXIT
   END DO
   IF (ERROR)  STOP '**** Invalid parameters ****'
   STEP = ISTEP * 60000.d0    ! msec
   WRITE (CMOMINIT, "(I4,2(1X,2I2.2))")  INITIM
   NRES = NINT(DLIT * 86400000.d0 / STEP) + 1
! Waves:
   VOPROS = 'INPUT  Wave Groups :'
!*      CALL OPFILE (MGRW,FILNAM(1),EXTGRW,VOPROS,FORMAF,RDI,L0,FULLPATH,LENPATH)
   OPEN (MGRW, FILE = grw_filename, status = 'old', action = 'read')
! Results:
!     VOPROS = 'OUTPUT: Tidal effect:'
!     CALL OPFILE (MOUT,FILNAM(3),EXTDAT,VOPROS,FORMAF,WRI,L0,FULLPATH,LENPATH)
   ARGUM = PUNKT
   CALL SMALET (L5,ARGUM(2:6))
   IF (ARGUM(2:2).EQ.' ')  ARGUM(2:2) = '_'
   IF (ARGUM(3:3).EQ.' ')  ARGUM(3:3) = '_'
   IF (ARGUM(4:4).EQ.' ')  ARGUM(4:4) = '_'
   IF (ARGUM(5:5).EQ.' ')  ARGUM(5:5) = '_'
   WRITE (FILNAM(3), "(A5,'_',3I2.2,'.dat')") ARGUM, mod(INITIM(1), 100), INITIM(2), INITIM(3)
   OPEN (MOUT, FILE = 'RESULTS.DAT', ACTION = 'WRITE')
   IF (OCNOUT .EQ. 'Y')  IDENT = 'BODY + OCEAN'
   CALL WRDATTIM (IDENT, -MOUT)
   SELECT CASE (KODSM)
   CASE(2)
      WRITE (MOUT,*) 'PROLET (after Wenzel):', '  Tidal EFFECT on the vertical displacement,  mm'
   CASE(3)
      WRITE (MOUT,*) 'PROLET (after Wenzel):', '  Tidal EFFECT on the SN displacement,  mm'
   CASE(4)
      WRITE (MOUT,*) 'PROLET (after Wenzel):', '  Tidal EFFECT on the WN displacement,  mm'
   CASE(5)
      WRITE (MOUT,*) 'PROLET (after Wenzel):', '  Tidal EFFECT on the SN tilt,  nrad'
   CASE(6)
      WRITE (MOUT,*) 'PROLET (after Wenzel):', '  Tidal EFFECT on the WE tilt,  nrad'
   CASE(7)
      WRITE (MOUT,*) 'PROLET (after Wenzel):', '  Tidal EFFECT Gorizontal deformation XX,  nanostrain'
   CASE(8)
      WRITE (MOUT,*) 'PROLET (after Wenzel):', '  Tidal EFFECT Gorizontal deformation YY,  nanostrain'
   CASE(9)
      WRITE (MOUT,*) 'PROLET (after Wenzel):', '  Tidal EFFECT Shear deformation,  nanostrain'
   CASE DEFAULt
      WRITE (MOUT,*) 'PROLET (after Wenzel):','  Tidal EFFECT on the Gravity, nm/s**2'
   END SELECT
   WRITE (MOUT,"(/(A71))") ECHO
! Filename for MESSAGES:
   FILNAM(4) = SUFFIX (FILNAM(3), SUFPRN)
!     CALL OPENFL (FILNAM(4),WRI,FULLPATH,LENPATH,LP)
    OPEN(LP, FILE = 'RESULTS.PRN', ACTION = 'WRITE')
   WRITE (LP,"(A71)")   ECHO
   WRITE (LP,"(/' INPUT <--- Wave Groups: ',A49)")  FILNAM(1)
   WRITE (LP,"( 'OUTPUT ---> Tidal EFFECT:',A49/)")  FILNAM(3)
   DEALLOCATE (ECHO, STAT = IERR)
   CLOSE (KANAL, STATUS = 'DELETE')
   CALL OPENFL (FILINI, WRI, FULLPATH, LENPATH, KANAL)
   WRITE (KANAL, 25) FILNAM, PUNKT, SIROTA, DOLGOT, HEIGHT, INITIM, DLIT, ISTEP, OCNOUT, KOD
   CLOSE (KANAL)
   IYC = 0
   ! CALL CLEADOWN (IYC)
   ISTEP = ISTEP * 60               ! sec
   STEP  = ISTEP * 1000.d0          ! millisec
   CALL READGRWOPIS (FILNAM(1), MAXGR, NGR, LINE, MGRW, MOUT)
   IF (OCNOUT .EQ. 'Y') CALL READGRWOPIS (FILNAM(1), MAXOCN, NWOCN, LINE, MGRW, -MOUT)
   RETURN
END SUBROUTINE BEGIN