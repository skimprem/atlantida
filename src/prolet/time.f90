! PROLET: calendar and time scale routines (from the original mprolet.f90).
module prolet_time
   use prolet_errors
   use prolet_text
   implicit none
   ! table Delta_T.dat (TDT - UTC), read once by UTC2TDT
   character(1000), private, save :: DT_FILE = ' '
   integer(4), private, save :: DT_N = 0
   real(8), private, save :: DT_Y(1000)
   character(9), private, save :: DT_MOM(1000)
   logical(4), private, save :: DT_WARNED = .false.
contains

SUBROUTINE DELTA_T_NEW_RUN ()
! A new prediction: the warning about the end of Delta_T.dat is written again
! to its protocol (the table itself stays cached).
   DT_WARNED = .FALSE.
END

SUBROUTINE CHTIM (CMOM,MAG,ERROR,JD45,IVREM,TIM)
! CMOM (character*21)  | JD45  (integer*4) - Num. of days since 31/12 1945
!                           | IVREM (integer*4), ms from begin of day JD45
! CMOM ('yyyy mmdd hhmm ss.sss')
!        123456789 123456789 1
! JD45 = -1 for 30/12 1945
!         0 for 31/12 1945
!         1 for 01/01 1946 etc
   Implicit none
   CHARACTER(21) :: CMOM
   CHARACTER(1) ::  MAG
   CHARACTER(4) ::  GODOLD
   INTEGER(4) ::    JD45, IVREM,  IH, MINUT, ISEC, IERR
   REAL(8) ::       TIM
   INTEGER(2) ::    IGOD, MES, IDEN, L
   CHARACTER(47) :: DIAGN
   LOGICAL(4) ::    ERROR

   GODOLD='-100'
   DIAGN='CHMOM: Missing a year in 1st moment'

   ERROR = .FALSE.
   IF (CMOM.EQ.' ')         CMOM      = '1945 1231'       ! TIM=0.d0
   IF (CMOM(1:4).EQ.' ')    CMOM(1:4) = GODOLD
   IF (CMOM(1:4).NE.GODOLD) GODOLD    = CMOM(1:4)
!     IF (GODOLD.EQ.' ')  CALL STOP666 (L47,DIAGN,L0)
!                              -------
   L = index(CMOM,'|')
   IF (L.GT.0)  CMOM(L:21) = '0000000000000000'

   READ (CMOM,"(BZ,I4,2(1X,2I2),1X,I2,1X,I3)",IOSTAT=IERR)&
!                        4       14  15 17 18 21
   &IGOD,MES,IDEN,IH,MINUT,ISEC,IVREM
   IF (IERR.EQ.0) THEN
!                     write (6,*) 'cmom      mag  ', cmom,' ',mag
!                     write (6,*) 'ig im id', igod,mes,iden
!                     write (6,*) 'h m s.s', ih,MINUT,isec,ivrem
!                     write (6,*) 'ivrem',ivrem
      IVREM = IVREM + (((IH*60) + MINUT)*60 + ISEC)*1000
!                     write (6,*) 'ivrem',ivrem
      IF (MAG.EQ.'Y') THEN
         MES = 1
         READ (CMOM(6:9),"(I4)")  IDEN
      END IF
      IF (IDEN.LT.1.OR.MES.LT.1&
      &.OR.(MAG.NE.'Y'.AND.(IDEN.GT.31.OR.MES.GT.12))&
      &.OR.IGOD.LT.1867.OR.IGOD.GT.2034) THEN
!                       (number of days INTEGER*2 supports interval 1867-2034)
         CALL ERRMOMENT (CMOM,ERROR)
!              ---------
         JD45  = 0
         ERROR = .TRUE.
      ELSE
!                   write (6,*) 'ig im id jd1945',igod,mes,iden,jd45
!                   write (*,*) 'ig im id jd1945',igod,mes,iden,jd45
         CALL JD1945 (IGOD,MES,IDEN,JD45)
!              ------  ------------> <---
!                   write (*,*) 'After JD1945   jd45=',jd45
      END IF
      TIM = JD45 * 86400000.d0 + IVREM
!                   write (*,*) 'After JD1945   jd45=',jd45
   ELSE
      CALL ERRMOMENT (CMOM,ERROR)
!            ---------
      JD45  = 0
      IDEN  = -1000
      ERROR = .TRUE.
   END IF
   RETURN
END

SUBROUTINE UTC2TDT (CMOM,DTA,YYYYMMDD,MUTC,LP, common_files_path)
! Delta_T (TDT - UTC) for the moment CMOM ('yyyy mmdd') from the table
! Delta_T.dat (half sum of the two neighbouring entries).
! The original re-read the table at every call, i.e. at every time step of
! the prediction; it is read once now (again only if the path changes).
   Implicit none
   INTEGER(4) :: MUTC, LP,  L, IERR, L39=39
   REAL(8) ::   DTA
   CHARACTER(2) ::  CMES, CDEN
   CHARACTER(4) ::  CGOD
   CHARACTER(5) ::  CHERR
   CHARACTER(39) :: DIAGN
   CHARACTER(9) ::  CMOM, YYYYMMDD
   character(*) :: common_files_path
   character(1000) :: FILTIM

   CHERR='ERROR'
   FILTIM=trim(common_files_path)//'Delta_T.dat'
   DIAGN='Missing C*** in DELTA_T.DAT'
   IF (FILTIM /= DT_FILE) THEN
      DT_FILE = ' '
      open(unit = mutc, file = filtim, action = 'read', status = 'old', iostat = ierr)
      IF (IERR /= 0) THEN
         CALL RAISE ('Cannot open file '//trim(FILTIM), 2)
         RETURN
      END IF
      L = 0
      DO
         L = L + 1
         READ (MUTC,*,IOSTAT=IERR)  CGOD
         IF (IERR.LT.0) CALL STOP666 (L39,DIAGN,LP)
         IF (IERR.GT.0) CALL STOPREAD (CHERR,FILTIM,L)
         IF (FAILED()) THEN
            close(mutc)
            RETURN
         END IF
         IF (CGOD.EQ.'C***')  EXIT
      END DO
      DT_N = 0
      DO
         DT_N = DT_N + 1
         IF (DT_N > size(DT_Y)) EXIT
         READ (MUTC,*,IOSTAT=IERR)  CGOD,CMES,CDEN,DT_Y(DT_N)
         IF (IERR.LT.0)  EXIT
         IF (IERR.GT.0) THEN
            CALL STOPREAD (CHERR,FILTIM,DT_N+L)
            close(mutc)
            RETURN
         END IF
         DT_MOM(DT_N) = CGOD//' '//CMES//CDEN
      END DO
      DT_N = DT_N - 1
      close(mutc)
      IF (DT_N < 2) THEN
         CALL RAISE ('No data in '//trim(FILTIM), 3)
         RETURN
      END IF
      DT_FILE = FILTIM
      DT_WARNED = .FALSE.
   END IF
!           CORRECTION  DTA FROM THE TABLE
   IF (CMOM.GT.DT_MOM(DT_N)) THEN
      DTA = DT_Y(DT_N)
      YYYYMMDD = DT_MOM(DT_N)       ! the original left it undefined here
      IF (.NOT. DT_WARNED) THEN
         DT_WARNED = .TRUE.
         WRITE (LP,"('//**** It is time to UPDATE  DELTA_T.dat'//)")
      END IF
   ELSE
      DO  L=2,DT_N
         IF (CMOM.LE.DT_MOM(L)) THEN
            DTA = (DT_Y(L-1)+DT_Y(L))*0.5
            YYYYMMDD = DT_MOM(L-1)     ! if to interpolate
            EXIT
         END IF
      END DO
   END IF
   RETURN
END

SUBROUTINE CMOMJDAY (CMOM,DJ)
! Moment CMOM ----> Julian day DJ
   Implicit none
   REAL(8) ::       DJ, TH, TM, TS
   CHARACTER(21) :: CMOM
   INTEGER(2) ::    IGOD, MONTH, IV, IDEN,&
   &KDM(12)
   CHARACTER(64) :: LINE

   KDM = (/0,31,59,90,120,151,181,212,243,273,304,334/)

   READ (CMOM,"(I4,1X,2I2,1X,2F2.0,1X,F5.2)")&
   &IGOD,MONTH,IDEN,TH,TM,TS
!                           write (*,*) '     cmom=',cmom
!                            write (*,*) '[ig...min',
!    1                                   igod,month,iden,th,tm,ts
   IF (MONTH.GE.1.AND.MONTH.LE.12) THEN
      IV = 0
      IF (MOD(INT(IGOD),4) .EQ. 0 .AND. MONTH .GT. 2)  IV = 1
      IGOD = IGOD - 1900
      DJ = 2415019.5d0 + ((TS/60.d0 + TM)/60.d0 + TH) /24.d0&
      &+ (365*IGOD + KDM(MONTH) + IDEN + (IGOD-1)/4 + IV)
   ELSE
      WRITE (LINE,"('CMOMJDAY: - Invalid Month in ',A12)")  CMOM
!*        CALL STOP666 (L53,LINE,LP)
!            -------
   END IF
   RETURN
END

SUBROUTINE TIMCH (TIM,MAG,CMOM,DENMES)
!     ================  ------> <----------
!  TIME - Time interval, ms since 31.12.1945 00:00:00
!   MAG = 'Y' - must be number 'nnnn' in CMOM instead of 'mmdd'
!     Output:
! CMOM = 'yyyy mmdd hhmm ss.sss'
!         123456789 123456789 1
!  'ss.sss' = ' ' IF NUMBER OF SECONDS IS ZERO.  CMOM = ' ' IF IVREM=0
! DENMES = dd.mm.gg (but if IVREM=0, nothing will be at all)

! IVREM - Time since JD45 begin, ms from begin of JD45 datum CMOM
!  JD45 - Day number since January 01 1946
!       = -1 for 30/12 1945
!          0 for 31/12 1945
!          1 for 01/01 1946 etc

   Implicit none
   REAL(8) ::       TIM
   CHARACTER(1) ::  MAG
   CHARACTER(21) :: CMOM
   CHARACTER(8) ::  DENMES
   INTEGER(4) ::    JD45, IVREM,  IDAY, NMIN, NSEC, NDEC
   INTEGER(2) ::    IY, IM, ID, IH=0, IGOD, k1=1

   JD45  = TIM / 86400000.d0            !  TIM<0 ( 1945 .)
   IVREM = TIM - JD45*86400000.d0
   IF (IVREM.LT.0.d0) THEN
      JD45  = JD45 -1
      IVREM = IVREM + 86400000.d0
   END IF
!                                write (*,*) 'jd45 ivrem',jd45,ivrem
   ID = JD45
   IM = 1
   IY = 1946
!                                write (*,"(i40,i3.2,i6)") iy,im,id
   CALL REDATE (IY,IM,ID,IH)
!          ------
!                                write (*,"(i40,i3.2,i6)") iy,im,id
   NMIN = IVREM / 60000
   NDEC = IVREM - NMIN * 60000
   NSEC = NDEC / 1000
   NDEC = NDEC - NSEC*1000
   NMIN = NMIN + NMIN/60*40

   WRITE (CMOM,"(I4,1X,2I2.2,1X,I4.4)")  IY,IM,ID,NMIN
!                    4  5   9   10   14
   WRITE (CMOM(16:21),"(I2.2,'.',I3.3)")  NSEC,NDEC
   IF (CMOM(19:21).EQ.'000')  CMOM(19:21) = ' '
   DENMES =' '
   IF (JD45.NE.0.AND.IVREM.NE.0)&
   &DENMES = CMOM(8:9)//'.'//CMOM(6:7)//'.'//CMOM(3:4)

   IF (MAG.EQ.'Y') THEN
      IGOD = IY
      CALL JD1945 (IGOD,k1,k1,IDAY)
!            ------
      IDAY = JD45 - IDAY + 1
      WRITE (CMOM(6:9),"(I4)")  IDAY
   END IF

   RETURN
END

subroutine timtill (initim,dlit,itim)
!     ==================  ----------> <---
! input:  initim, ihour - moment "from" (iyer, imes, iden), ihour
!         dlit - duration, days
! output: itim - iyer, imes, iden, ihour
   implicit none
   integer(4) ::    initim(4), itim(4),  jd45, ivrem
   real(8) ::       dlit,  tim
   character(21) :: cmom
   character(8) ::  denmes
   character(1) ::  magno
   logical(4) ::    error

   magno='n'
   
   write (cmom,"(i4,1x,2i2.2,i3.2,'00')")  initim
   call chtim (cmom,magno,error,jd45,ivrem,tim)
!          -----
!     tim = tim + dlit*86400 000.d0
   tim = tim + dlit*86400000.d0
   call timch (tim,magno,cmom,denmes)
!          -----
   read (cmom,"(i4,2(1x,2i2,i3))")  itim    !  year month day hour
   return
end

SUBROUTINE REDATE (ITY,ITM,ITD,ITH)
!     =================
! REDUCTION OF DATE WHEN  HOUR > 24   (Like Wenzel's ETERNA)

! ITY, ITM, ITD, ITH - FULL YEAR (AS 1988), MONTH, DAY, HOUR
! ANY OF PARAMETERS MAY BE CHANGED BY THIS SUBROUTINE

! When input ITD=nnnnn (but less then 32000) - day number since
! 01/ITM of the year ITY, full day will be in output. For example, if
!         CALL REDATE (1946, 1, 19784, 0),
! where nnn=1 for Jan. 01 1946, true date March 01 2000 will be at return

   Implicit none
   INTEGER(2) ::    ITY, ITM, ITD, ITH, KDM, KAS, J, ID(12,0:1)
   CHARACTER(45) :: DIAGN
!     SAVE         ID
   DIAGN='Year<1880. Integer Overflow?'
   DATA         ID/31,28,31,30,31,30,31,31,30,31,30,31,&
   &31,29,31,30,31,30,31,31,30,31,30,31/

   DO  WHILE (ITH.LT.0)
      ITH = ITH + 24
      ITD = ITD - 1
   END DO

   DO  WHILE (ITH.GT.23)
      ITH = ITH - 24
      ITD = ITD + 1
   END DO

   DO  WHILE (ITD.LE.0)
      KAS = mod((ITY+(ITM+33)/12),4)/3
      ITD = ITD + 365 + KAS
      ITY = ITY - 1
!       IF (ITY.LE.1880)  CALL STOP666 (L45,DIAGN,L0)
   END DO             !     -------

   DO  J=1,32000
      KAS = mod(ITY+3,4)/3
      IF (ITY.EQ.1900)  KAS = 0
      KDM = ID(ITM,KAS)
      IF (ITD.LE.KDM)  EXIT
      ITD = ITD - KDM
      ITM = ITM + 1
      IF (ITM.EQ.13) THEN
         ITM = 1
         ITY = ITY + 1
         KAS = mod(ITY+3,4)/3
      END IF
   END DO

   RETURN
END

SUBROUTINE JD1945 (IY,IM,ID,JD45)
!     =================! Convertion date (IY full,IM,ID) into Julian day JD45 since 31/12 1945
!   Result        -1 for 30/12 1945
!          0 for 31/12 1945
!          1 for 01/01 1946 etc
   Implicit none
   INTEGER(4) :: JD45, IY4
   INTEGER(2) :: IY, IM, ID,  IV, KDM(12)
   DATA      KDM/0,31,59,90,120,151,181,212,243,273,304,334/
!                     write (*,*) ' JD1945 g m d iv', jd45,IY,im,id,iv
   IV  = 0
   IY4 = IY    ! Convert to Integer*4
   IF (mod(IY4,4).EQ.0.AND.IY.NE.1900.AND.IM.GT.2)  IV = 1
   JD45 = IY4 - 1900
   JD45 = (365*JD45 + KDM(IM) + ID + (JD45-1)/4 + IV) - 16801
!                                                46*365.25=16801.50
!                         write (*,*) 'JD1945: jd45',jd45
   RETURN
END

SUBROUTINE ERRMOMENT (CMOM,ERROR)
   Implicit none
   CHARACTER(21) :: CMOM
   LOGICAL(4) ::    ERROR
!                        123456789 123456789 123456789 123456
   CHARACTER(36) :: LINE
   LINE='                        To continue?'
   LINE(1:21) = CMOM
!*      IDUMMY4 = messageboxqq (LINE//' 'C,
!*     1         'ERROR in Input moment:'C,
!*     2          MB$OKCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONQUESTION)
!*      IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ( )
!                                       --------
   ERROR = .TRUE.
   RETURN
END

REAL(8) FUNCTION PYTHAGOR (A,B)
! Computes dsqrt(A*A+B*B) without destructive underflow or overflow
!(From "Numerical Recipies in Fortran", 2d edit., p.62)
   Implicit none
   REAL(8) :: A, B,  ABSA, ABSB

   ABSA = dabs(A)
   ABSB = dabs(B)
!      IF (ABSA.GT.ABSB) THEN
!        PYTHAGOR = ABSA*dsqrt(1.d0 + (ABSB/ABSA)**2)
!          ELSE
!        IF (ABSB.EQ.0.d0) THEN
!          PYTHAGOR = 0.d0
!          ELSE
!          PYTHAGOR = ABSB*dsqrt(1.d0 + (ABSA/ABSB)**2)
!	    END IF
!      END IF
   PYTHAGOR = dsqrt((ABSA)**2 + (ABSB)**2)
   RETURN
END

FUNCTION GETTIM0 (MODE,TIM,IGOD,CYYYY)
! Returns TIM0=TIM at the eve  of New Year (31/12 00:00)
!         TIM0=TIM+1 at the moment when New Year begins
! MODE = 'T' - Any Real*8 moment of this year
!      = 'I' - Integer*4   year
!      = 'C' - Character*4 year
   Implicit none
   REAL(8) ::       TIM, GETTIM0
   CHARACTER(1) ::  MODE, MAGNO
   INTEGER(4) ::    IGOD,  JD45, IVREM
   CHARACTER(4) ::  CYYYY
   CHARACTER(21) :: CMOM
   CHARACTER(8) ::  DENMES
   LOGICAL(4) ::    ERROR

   MAGNO='N'

   SELECT CASE (MODE)
    CASE ('T')
      CALL TIMCH (TIM,MAGNO,CMOM,DENMES)
!            -----
    CASE ('I')
      WRITE (CMOM,"(I4)")  IGOD
    CASE ('C')
      CMOM = CYYYY
    CASE DEFAULT
      CALL RAISE ('Trap in GETTIM0')
      GETTIM0 = 0.d0
      RETURN
   END SELECT
   CMOM(5:21) = ' 0101 0000'
!                     write (*,*) 'cmom=',cmom
   CALL CHTIM (CMOM,MAGNO,ERROR,JD45,IVREM,GETTIM0)
!          -----                  <-no need->
   GETTIM0 = GETTIM0 - 86400000.d0
   RETURN
END

end module prolet_time
