SUBROUTINE UTC2TDT (CMOM,DTA,YYYYMMDD,MUTC,LP, common_files_path)
! Arguments CMOMUTC are for DTY that have the step 1 s.
! So we get Delta_T from array DTY with error no more 1 s.
!     USE MSFLIB
   Implicit none
   INTEGER(4) :: MUTC, LP,  NTAB, L, IERR, L39=39
   REAL(8) ::   DTY(1000), DTA
   CHARACTER(2) ::  CMES, CDEN
   CHARACTER(4) ::  CGOD
   CHARACTER(5) ::  CHERR
   character(len=:), allocatable :: FILTIM
   CHARACTER(39) :: DIAGN
   CHARACTER(9) ::  CMOM, YYYYMMDD,  CMOMUTC(1000)
   character(*) :: common_files_path
   LOGICAL(4) ::    FIRST, FIRSTWR

   CGOD=' '
   CHERR='ERROR'
   FILTIM=common_files_path//'Delta_T.dat'
   DIAGN='Missung C*** in DELTA_T.DAT'
   FIRST=.TRUE.
   FIRSTWR=.TRUE.
!             READING TABLE  UTC --> TDT
   IF (FIRST) THEN
! Opening table UTC --> TDT (Terrestial Dynamic Time)
      FIRST = .FALSE.
      ! L = -MUTC
      ! CALL HELP (FILTIM,L)
      open(unit = mutc, file = filtim, action = 'read', status = 'old')
      rewind(unit = mutc)
      L = 0
      DO
         L = L + 1
         READ (MUTC,*,IOSTAT=IERR)  CGOD
         IF (IERR.LT.0) CALL STOP666 (L39,DIAGN,LP)
         IF (CGOD.EQ.'C***'.OR.CGOD.EQ.'С***')  EXIT  ! lat/rus
      END DO
      NTAB = 0
      DO
         NTAB = NTAB + 1

         READ (MUTC,*,IOSTAT=IERR)  CGOD,CMES,CDEN,DTY(NTAB)
         IF (IERR.LT.0)  EXIT
         IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILTIM,NTAB+L)
         CMOMUTC(NTAB) = CGOD//' '//CMES//CDEN
      END DO
      NTAB = NTAB - 1
   END IF
!           CORRECTION  DTA FROM THE TABLE
   IF (CMOM.GT.CMOMUTC(NTAB)) THEN
      DTA = DTY(NTAB)
      IF (FIRSTWR) THEN
         FIRSTWR = .FALSE.
         WRITE (LP,"('//**** It is time to UPDATE  DELTA_T.dat'//)")
      END IF
   ELSE
      DO  L=2,NTAB
         IF (CMOM.LE.CMOMUTC(L)) THEN
            DTA = (DTY(L-1)+DTY(L))*0.5
!            YYYYMMDD = CMOMUTC(L)
            YYYYMMDD = CMOMUTC(L-1)     ! if to interpolate
            EXIT
         END IF
      END DO
   END IF
   RETURN
END
