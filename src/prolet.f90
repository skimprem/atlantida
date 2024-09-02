! program main
!    implicit none
!    character(1000) :: arg
!    character(1000) :: wave, ocean, seamer, messages
!    character(1000) :: station
!    character(1000) :: ini, grw_filename, common_files_path 
!    character(1000), dimension(4) :: files
!    character(1) :: ocnout
!    integer(4), dimension(4) :: initim
!    integer(4) :: year, month, day, unknown
!    real(8) :: latitude, longitude, dlit, step
!    real(4) :: height
!    integer(4) :: i
!    integer(1) :: code
   
!    i = 0
!    do while(i < command_argument_count())
!       i = i + 1
!       call get_command_argument(i, arg)
!       select case(arg)
!       case('--wave')
!          i = i + 1
!          call get_command_argument(i, arg)
!          wave = trim(adjustl(arg)) 
!       case('--ini')
!          i = i + 1
!          call get_command_argument(i, arg)
!          ini = trim(adjustl(arg)) 
!       case('--ocean')
!          i = i + 1
!          call get_command_argument(i, arg)
!          ocean = trim(adjustl(arg)) 
!       case('--seamer')
!          i = i + 1
!          call get_command_argument(i, arg)
!          seamer = trim(adjustl(arg)) 
!       case('--messages')
!          i = i + 1
!          call get_command_argument(i, arg)
!          messages = trim(adjustl(arg)) 
!       case('--station')
!          i = i + 1
!          call get_command_argument(i, arg)
!          station = trim(adjustl(arg)) 
!       case('--latitude')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) latitude
!       case('--longitude')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) longitude
!       case('--height')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) height
!       case('--year')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) year
!       case('--month')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) month
!       case('--day')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) day
!       case('--unknown')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) unknown
!       case('--dlit')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) dlit
!       case('--step')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) step
!       case('--ocnout')
!          i = i + 1
!          call get_command_argument(i, arg)
!          ocnout = trim(adjustl(arg))
!       case('--code')
!          i = i + 1
!          call get_command_argument(i, arg)
!          read(arg, *) code
!       case('--grw')                          ! path to *.grw
!          i = i + 1                           !
!          call get_command_argument(i, arg)   !
!          grw_filename = trim(adjustl(arg))   !
!       case('--common')                       ! path to dir with files:
!          i = i + 1                           ! Delta_T.dat
!          call get_command_argument(i, arg)   ! WAVE-B.LST
!          common_files_path = trim(adjustl(arg)) !
!       end select
!    end do

!    files(1) = wave
!    files(2) = ocean
!    files(3) = seamer
!    files(4) = messages
!    initim(1) = year
!    initim(2) = month
!    initim(3) = day
!    initim(4) = unknown

!    call prolet(ini, files, station, latitude, longitude, height, initim, dlit, step, ocnout, code, grw_filename, common_files_path)

! end program main

module inout
   real(8), dimension(:,:), allocatable :: prdata
   integer(4), dimension(:, :), allocatable :: date_time
end module inout

module routines

contains

subroutine prolet(filini, filnam,&   !
            station_name,&
            latitude,&
            longitude,&
            height,&
            initim,&
            dlit,&
            step,&
            ocnout,&
            kod,&
            grw_filename, common_files_path)
!            P R O L E T
! 2 - vertical shifts
! 3 - SN shifts
! 4 - WE shifts
! COMPUTATION OF TIDAL EFFECT
! PR -iliv
! O  -cean
! L  -oad
! ET -erna

! Parameters and functions removed at PRILET ---> PROLET:
! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! COMP='Z', TIP='C', ETERGRP='GRP', MODE='R' RIGID='R', UNITS='uGal' only.
! RIGID, AZIM, ORIG - No need.
! WHATTODO was replaced with OK
! Removed output of file .GRF.
! Removed CTED development.

! INITIAL EPOCH = START MOMENT for computation (CMOMINIT)

! Wenzel's format "6" ("precise")   (i4,2i2,1x,3i2,6f10.3)
!|                  nm/s/s
!|C**************************************************************
!|77777777            0.000     0.000     0.000     0.000
!|19921125 140800  1226.128     6.870   803.679   467.678
!|19921125 140900  1227.583     6.903   805.466   467.568
!|19921125 141000  1228.986     6.941   807.252   467.432
!|...
!|99999999
!|88888888
!|123456789 123456789 123456789 123456789 123456789 123456789
use inout
IMPLICIT NONE
INTEGER(4) ::     MAXW,      MAXGR,     MAXOCN
PARAMETER    (MAXW=1200, MAXGR=512, MAXOCN=15)

real(8) :: latitude, longitude
integer(4) :: initim(4)
integer(4) :: istep
integer(1) :: kod

REAL(8) :: AMPLW1(MAXW),AMPLW(MAXW),FAZEW(MAXW),FREQW(MAXW),&
BODYW(MAXW),AZIM=0.d0, GRAV, DC,FAZSM(MAXW),&
TIDEGR, TIDE, TIDEBODY, TIDEOCN,TIDEGRS,HSM(MAXW),HS(MAXW),&
TM, JDINIT, JD, D1,GE,FAZS,SPI,PTN,TIDE1,FAZSMM(MAXW),&
TIM0, DLIT, STEP, TIM, TIMSTA, TOUT,& !, GETTIM0
DVAPI=6.283185307179586476925d0

REAL(8), ALLOCATABLE, DIMENSION(:) :: AMPFACTOR,&                        ! Maxgr
FAZSHIFT,FAZSHIFT1,&! Maxgr
AMPOCN,&                           ! Nwocean
FAZOCN,&                            ! Nwocn
AMPFACTOROC,&
FAZSHIFTOC

REAL(4) :: HEIGHT, R1=1.0
REAL(8) :: DTA0,DTA, l_str, hh

!*      CHARACTER*48  SARDTEXT

INTEGER(2), allocatable, dimension(:) :: N1,   N2,&         ! Maxgr
NUMROCN                          ! Nwocn

integer(2) :: NSTA, NFIN, IW, IYC=0, IYTIM

INTEGER(4) :: JG, NGR=1, IC=0, NRES, NW, NWOCN, JD45, JJ,&  !NSUT,
LENPATH=0, IDUMMY4, IERR, L0=0,&
! Files:
MGRW=1, MOUT=3, LP=66, IUN4=4, IUN14=14, MUTC=8, LMIN1=-1

INTEGER(4) :: AW=7, AWS=9, MPPR=13, MP=11, MGR=12, MG=14, MGRWW=10

CHARACTER(4) :: WOO, WOO1,woo2

CHARACTER(5) :: CHEOF
INTEGER(4) :: KOLST, numb
INTEGER(1) :: KODSM, DEGREE(MAXW)
INTEGER(4) :: W,L,i,j,IOSS,ii
CHARACTER(70) :: LINEW, LINEA, line
REAL(8) :: AMPL, SAMPL, FOZ, AOZ, pi, rspi, gspi, condef
real(8) :: facta,aza,faza, cs,ss,ampli,delta
CHARACTER(12) ::  KA, aoo, foo, tp, oo, F1, F2
CHARACTER(5) ::   KW, KL
CHARACTER(1) ::   OCNOUT, CHARN, CHART
CHARACTER(4) ::   MODEL, BLANK4
CHARACTER(6), ALLOCATABLE, DIMENSION(:) :: NAMEGR,& ! Ngr
                                          NAMEWAV  ! Nwocn
CHARACTER(8) ::   DENMES, CUNIT
CHARACTER(9) ::   YYYYMMDD
CHARACTER(12) ::  station_name
CHARACTER(48) ::  FILNAM(4)
!                   1) INPUT Wave groups       3) OUTPUT for SEAMER
!                   2) The same for OcLoadCor  4) OUTPUT Messages
CHARACTER(260) :: FULLPATH
CHARACTER(21) ::  CMOMINIT, CMOM
CHARACTER(30) ::  SAPKA
LOGICAL(4) ::    OUTALL, ERROR
character(1000) :: grw_filename, common_files_path 
character(1000) :: filini

! By default:
! DATA  FILNAM/'Ledovo.grw',  ' ',&
! &'RESULTS.dat', 'PROTOCOL.prn'/,&
! &station_name/'Protvino'/, latitude/54.86667/, longitude/37.2166/,&
! &OCNOUT/'N'/, HEIGHT/120./,&
! &CMOMINIT/'2008 0601 0000'/, DLIT/31.d0/, STEP/60.d0/

CHEOF='-EOF-'
LINE=' '
CHARN='N'
CHART='T'
MODEL='TAMU'
BLANK4=' '
CUNIT='nm/s**2'
FULLPATH=' '
SAPKA='Body+Ocean     BODY      Ocean'
OUTALL=.TRUE.
D1=2.63358352855
GE=9.79828685
CONDEF=42.140835
CALL BEGIN (filini, FILNAM,&   !
            station_name,&
            latitude,&
            longitude,&
            HEIGHT,&
            INITIM,&
            DLIT,&
            ISTEP,&
            OCNOUT,&
            KOD,&
            grw_filename,&
CMOMINIT,STEP,NRES,MAXGR,NGR,MAXOCN,NWOCN,IYC,FULLPATH,LENPATH,MGRW,MOUT,LP,KODSM)

SPI=(latitude*DVAPI)/360.d0
RSPI=6371000.D0*(1.D0+0.00335282*(0.333333333-SIN(SPI)*SIN(SPI)))
GSPI=9.79828685*(1.D0+0.0053024*SIN(SPI)*SIN(SPI))
ALLOCATE (AMPFACTOR(NGR),FAZSHIFT(NGR),N1(NGR),N2(NGR),&
FAZSHIFT1(NGR),AMPFACTOROC(NGR),FAZSHIFTOC(NGR),NAMEGR(NGR), STAT=IERR)
! IF (IERR.NE.0)  CALL STOPMEMO ()
IF (OCNOUT.EQ.'Y') THEN
   ALLOCATE (AMPOCN(NWOCN), FAZOCN(NWOCN), NUMROCN(NWOCN),NAMEWAV(NWOCN), STAT=IERR)
   ! IF (IERR.NE.0)  CALL STOPMEMO ()
END IF
CALL CHTIM (CMOMINIT,CHARN,ERROR,JD45,IDUMMY4,TIMSTA)
TIM0 = GETTIM0 (CHART,TIMSTA,L0,BLANK4)  ! TIM0 at New Year moment
CALL UTC2TDT (CMOMINIT(1:9),DTA0,YYYYMMDD,MUTC,LP, common_files_path)
! JDINIT - Julian date for initial epoch
CALL CMOMJDAY (CMOMINIT,JDINIT,LP)
! Tidal force development from tidal potential development
CALL ETPOTA (MODEL,latitude,longitude,HEIGHT,GRAV,AZIM,IC,CMOMINIT,JDINIT,DTA0,&
MAXW,NW,AMPLW,FREQW,FAZEW,BODYW,CHARN,CUNIT,OUTALL,IUN4,IUN14,LP,AW,KODSM,DEGREE,rspi,gspi,common_files_path)
SELECT CASE (KODSM)
CASE(2:6)
   WRITE (MOUT,"(/' '/)")
CASE DEFAULT
   WRITE (MOUT,"(/' Constant term (Mo+So) =',F9.3/)") AMPLW(1) + AMPLW(2)
END SELECT
REWIND MGRW
DO  WHILE (LINE(1:4).NE.'C***')   ! lat/rus
   READ (MGRW,"(A4)",IOSTAT=IERR)  LINE
   IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM(1),LMIN1)
END DO
OPEN (AWS,FILE='ssampl.txt')
OPEN(MPPR,FILE='pr.txt')
REWIND AW
WOO=' '
WOO1=' '
AMPL=0.00
SAMPL=0.00
FOZ=0.00
AOZ=0.00
KOLST=0
LINEW=' '
KA=' '
DO WHILE(WOO.NE.'***')
   READ(AW,'(A70)') LINEW
   WOO=ADJUSTL(LINEW(2:5))
   IF(WOO.NE.' ') THEN
      KA=ADJUSTL(LINEW(9:22))
      READ(KA,'(F12.8)') AMPL
      WRITE(AWS,'(A5,4X,F12.8)') WOO,AMPL
      KOLST=KOLST+1
   ENDIF
   AMPL=0.00
ENDDO
OPEN (4,FILE='EX.TXT')
REWIND MGRW
KW=' '
LINEW=' '
WOO=' '
AOO=' '
FOO=' '
W=0
L=0
I=1
II=0
DO WHILE(IS_IOSTAT_END(MGRW))
   PRINT *, IS_IOSTAT_END(MGRW)
   READ(MGRW,'(A70)') LINEW
   IF (LINEW(1:11).EQ.'C**********') THEN
!*      IF (LINEW(1:11).EQ.'C***') THEN
      II=4
      LINEW=' '
      READ(MGRW,'(A70)') LINEW
      KW=LINEW(2:7)
      READ(KW,'(I6)') W
      LINEW=' '
      DO WHILE(I<=W)
         READ(MGRW,'(A70)') LINEW
         WRITE(4,*) LINEW
         I=I+1
      ENDDO
   ENDIF
ENDDO
REWIND MGRW
OPEN(MP,FILE='waf.txt')
REWIND 4
REWIND MGRW
REWIND AWS
LINEW=' '
KL=' '
WOO=' '
WOO1=' '
WOO2=' '
FOO=' '
LINEA=' '
CS=0.00
SS=0.00
DELTA=0.00
PI=3.14159265
AMPLI=0.00
JG=1
OPEN (MGR, FILE='deltaf.txt')
OPEN (MG, FILE='amp.txt')
DO WHILE(IS_IOSTAT_END(MGRW))
   READ(MGRW,'(A70)') LINEW
   IF(LINEW(1:4).EQ.'C***') THEN
!*      IF (LINEW(1:11).EQ.'C**********') THEN
      LINEW=' '
      READ(MGRW,'(A70)') LINEW
      KL=LINEW(2:7)
      READ(KL,'(I5)') L
      DO WHILE(L/=0)
         LINEW=' '
         READ(MGRW,'(A70)') LINEW
         WOO=ADJUSTL(LINEW(53:56))
         FOO=ADJUSTL(LINEW(35:42))
         F1=ADJUSTL(LINEW(14:22))
         F2=ADJUSTL(LINEW(24:32))
         READ(F1,'(F12.8)') FAZSM(JG)
         READ(F2,'(F12.8)') FAZSMM(JG)
         READ(FOO,'(F12.8)') DELTA
         WRITE(MGR,'(A5,4X,F12.8,1X,F12.8)') WOO,DELTA
         L=L-1
         JG=JG+1
      ENDDO
   ENDIF
ENDDO
REWIND MGR
J=1
REWIND 4
LINEA=' '
LINEW=' '
FOO=' '
DELTA=0.00
WOO=' '
FOZ=0.00
AOZ=0.00
TP=' '
OO=' '
DO WHILE(W>0)
   READ(4,'(A70)') LINEA
   WOO2=ADJUSTL(LINEA(2:6))
!*      WOO2=ADJUSTL(LINEA(54:55))
   TP=ADJUSTL(LINEA(15:22))
   FOO=ADJUSTL(LINEA(24:32))
   READ (TP,'(F12.8)') AOZ
   READ(FOO,'(F12.8)') FOZ
   REWIND MGR
   DO WHILE(.NOT.IS_IOSTAT_END(MGR))
      READ(MGR,'(A70)') LINEW
      WOO=ADJUSTL(LINEW(2:6))
      FOO=ADJUSTL(LINEW(11:24))
      READ(FOO,'(F12.8)') DELTA
      IF (WOO2.EQ.WOO) THEN
         WRITE(MG,'(A5,3(4X,F12.8))') WOO2, DELTA,FOZ,AOZ
      ENDIF
   ENDDO
   W=W-1
ENDDO
REWIND AWS
REWIND MG
LINEW=' '
LINEA=' '
WOO2=' '
FOO=' '
TP=' '
OO=' '
DO WHILE(KOLST>0)
   READ(AWS,'(A70)')LINEA
   WOO1=ADJUSTL(LINEA(2:5))
   AOO=ADJUSTL(LINEA(10:21))
   READ(AOO,'(F12.8)') AMPLI
   REWIND MG
   DO WHILE(IS_IOSTAT_END(MG))
      READ(MG,'(A70)') LINEW
      WOO2=ADJUSTL(LINEW(2:6))
      TP=ADJUSTL(LINEW(11:20))
      FOO=ADJUSTL(LINEW(25:36))
      OO=ADJUSTL(LINEW(41:52))
      READ(TP,'(F12.8)') DELTA
      READ(FOO,'(F12.8)') FOZ
      READ(OO,'(F12.8)') AOZ
      IF(WOO1.EQ.WOO2) THEN
         IF(OCNOUT.EQ.'Y') THEN
            CS=AMPLI*DELTA+AOZ*COS(FOZ*PI/180.D0)
            SS=AOZ*SIN(FOZ*PI/180.D0)
         ELSE
            CS=AMPLI
            SS=0
         ENDIF
         AZA=SQRT(CS*CS+SS*SS)
         FAZA=ATAN(SS/CS)*(180.D0/PI)
         FACTA=AZA/AMPLI
         WRITE(MP,'(A5,4X,F12.8,4X,F12.8)') WOO1, FACTA, FAZA
         WRITE(MPPR,'(A5,3(4X,F12.8))') WOO1, CS,SS, AZA
      END IF
   ENDDO
   KOLST=KOLST-1
END DO
REWIND MP
REWIND (MGR)
LINEW=' '
JG=1
FOO=' '
DO WHILE(IS_IOSTAT_END(MGR))
   READ(MGR,'(A70)') LINEW
   FOO=ADJUSTL(LINEW(11:24))
   READ(FOO,'(F12.8)') HS(JG)
   JG=JG+1
ENDDO
REWIND MGRW
REWIND MGR
IF (KODSM==0) THEN
   DO  JG=1,NGR
      NSTA   = N1(JG)
      NFIN   = N2(JG)
      DO  IW=1,MAXW
!*	      AMPLW1(IW)=AMPLW(IW)*BODYW(IW)
         AMPLW1(IW)=AMPLW(IW)
      END DO
   END DO
ELSE
!*      SPI=(latitude*DVAPI)/360.d0
!*	rspi=6371000.d0*(1.d0+0.00335282*(0.333333333-sin(spi)*sin(spi)))
!*	gspi=9.79828685*(1.d0+0.0053024*sin(spi)*sin(spi))
   DO  JG=1,NGR
      NSTA   = int(FAZSM(JG), kind = 2)
      NFIN   = int(FAZSMM(JG), kind = 2)
      FAZS=FAZSM(JG)
!*      hsq=hs(jg)
      DO  IW=1,MAXW
         IF (KODSM < 2) THEN
            AMPLW1(IW)=AMPLW(IW)*BODYW(IW)
         ENDIF
         IF (KODSM==7 .or. kodsm==8 .or. kodsm==9) THEN
!*         AMPLW1(iw)=condef*AMPLW(iw)*hsq
            AMPLW1(IW)= CONDEF*AMPLW(IW)
         ENDIF
         IF (DEGREE(IW)==2) THEN
            IF (KODSM==2) THEN
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN   ! check
                  PTN=0.d0
                  hh=0.00016
                  pi=dvapi/2                                       !
                  PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                 !
                  IF (PTN>=0.d0) THEN                             !
                     AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*&       !
                     &(1.5*dsin(SPI)*dsin(SPI)-0.5+((4*pi/5)**(1.0/2.0)*hh))*1000.d0
                  ENDIF                                           !
                  IF (PTN<0.d0) THEN                              !
                     AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*&       !
                     &(1.5*dsin(SPI)*dsin(SPI)-0.5+((4*pi/5)**(1.0/2.0)*hh))*1000.d0
                  ENDIF                                           !
               ENDIF
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN      !  check
                  AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*dcos(SPI)*& !
                  &dcos(SPI)*1000.d0                                 !
               ENDIF                                              !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN           !check
                  PTN=0.d0                                                    !
                  PTN=dsin(SPI)*dcos(SPI)                                     !
                  IF (PTN>0.d0) THEN                                          !
                     AMPLW1(IW)=2*D1/GE*AMPLW(IW)*HS(JG)*dsin(SPI)*dcos(SPI)*1000.d0                                                     !
                  ENDIF                                                        !
                  IF (PTN<0.d0) THEN                                           !
                     AMPLW1(IW)=2*D1/GE*AMPLW(IW)*HS(JG)*dsin(SPI)*dcos(SPI)*1000.d0                                                     !
                  ENDIF                                                        !
               ENDIF                                                        !
            ENDIF
            IF (KODSM==3) THEN
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !check
                  PTN=0.d0                                                   !
                  PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                            !
                  IF (PTN>0.d0) THEN                                         !
                     AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*3.d0*dsin(SPI)*&    !
                     &dcos(SPI)*1000.d0                                         !
                  ENDIF                                                      !
                  IF (PTN<0.d0) THEN                                         !
                     AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*3.d0*dsin(SPI)*&    !
                     &dcos(SPI)*1000.d0                                         !
                  ENDIF                                                      !
               ENDIF                                                      !
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !check
                  AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*dsin(2.d0*SPI)*1000.d0     !
               ENDIF                                                      !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !check
                  PTN=0.d0                                                !
                  PTN=dsin(SPI)*dcos(SPI)
                  l_str=0.00064                                 !
                  IF (PTN>0.d0) THEN                                      !
                     AMPLW1(IW)=2*D1/GE*AMPLW(IW)*(HS(JG)*dcos(2*SPI)-l_str)*1000.d0
                  ENDIF                                                   !
                  IF (PTN<0.d0) THEN                                      !
                     AMPLW1(IW)=2*D1/GE*AMPLW(IW)*(HS(JG)*dcos(2*SPI)-l_str)*1000.d0
                  ENDIF                                                   !
               ENDIF                                                   !
            ENDIF
            IF (KODSM==4) THEN
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                  AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000.d0
               ENDIF
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !check
                  AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*2*dcos(SPI)*1000.d0 !
               ENDIF                                                   !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !check
                  PTN=0.d0                                                !
                  PTN=dsin(SPI)*dcos(SPI)                                 !
                  IF (PTN>0.d0) THEN                                      !
                     AMPLW1(IW)=2*D1/GE*AMPLW(IW)*HS(JG)*dsin(SPI)*1000.d0
                  ENDIF                                                   !
                  IF (PTN<0.d0) THEN                                      !
                     AMPLW1(IW)=2*D1/GE*AMPLW(IW)*HS(JG)*dsin(SPI)*1000.d0
                  ENDIF                                                   !
               ENDIF                                                   !
            ENDIF
         ENDIF
         IF (DEGREE(IW)==3) THEN
            IF (KODSM==2) THEN
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN     !check
                  PTN=0.d0                                                  !
                  PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)                   !
                  IF (PTN>0.d0) THEN                                        !
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*& !
                     &HS(JG)*dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)*1000.d0      !
                  ENDIF                                                     !
                  IF (PTN<0.d0) THEN                                        !
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*& !
                     &HS(JG)*dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)*1000.d0     !
                  ENDIF                                                     !
               ENDIF                                                     !
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                  IF (PTN>0.d0) THEN                                    !
                     AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*&  !
                     &dcos(SPI)*dcos(SPI)*dsin(SPI)*1000.d0               !
                  ENDIF                                                 !
                  IF (PTN<0.d0) THEN                                    !
                     AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*& !
                     &dcos(SPI)*dcos(SPI)*dsin(SPI)*1000.d0                !
                  ENDIF                                                 !
               ENDIF                                                 !
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !check
                  PTN=0.d0                                              !
                  PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   !
                  IF (PTN>0) THEN                                       !
                     AMPLW1(IW)=(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*& !
!     1 (2.5*(dsin(SPI)**3)-1.5*dsin(SPI))*dcos(DC)
                     &(2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI))*1000.d0 !
                  ENDIF                                                 !
                  IF (PTN<0) THEN                                       !
                     AMPLW1(IW)=(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*& !
!     1 (2.5*(dsin(SPI)**3)-1.5*dsin(SPI))*dcos(DC)
                     &(2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI))*1000.d0 !
                  ENDIF                                                 !
               ENDIF
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)**3                                      !
                  IF (PTN>0) THEN                                       !
                     AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*(dcos(SPI)**3)*1000.d0
                  ENDIF                                                 !
                  IF (PTN<0) THEN                                       !
                     AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*(dcos(SPI)**3)*1000.d0
                  ENDIF
               ENDIF
            ENDIF
            IF (KODSM==3) THEN
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                  IF (PTN>0.d0) THEN                                    !
                     AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*&  !
                     &dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*1000.d0
                  ENDIF                                                 !
                  IF (PTN<0.d0) THEN                                    !
                     AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*&   !
                     &dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*1000.d0
                  ENDIF                                                         !
               ENDIF                                                         !
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
                  IF (PTN>0.d0) THEN
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*&  !
                     &HS(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*&  !
                     &dcos(SPI)+1)*1000.d0                                !
                  ENDIF                                                 !
                  IF (PTN<0.d0) THEN
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*&  !
                     &HS(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*&  !
                     &dcos(SPI)+1)*1000.d0                                      !
                  ENDIF                                                      !
               ENDIF                                                      !
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !check
                  PTN=0.d0                                              !
                  PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   !
                  IF (PTN>0.d0) THEN                                    !
                     AMPLW1(IW)=(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*&    !
                     &(7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*1000.d0 !
                  ENDIF                                                      !
                  IF (PTN<0.d0) THEN                                         !
                     AMPLW1(IW)=(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*&    !
                     &(7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*1000.d0 !
                  ENDIF                                                      !
               ENDIF
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)**3                                      !
                  IF (PTN>0) THEN                                       !
                     AMPLW1(IW)=3*D1/GE*AMPLW(IW)*HS(JG)*&            !
                     &(dcos(SPI)**2)*dsin(SPI)*1000.d0                    !
                  ENDIF                                                 !
                  IF (PTN<0) THEN                                       !
                     AMPLW1(IW)=3*D1/GE*AMPLW(IW)*HS(JG)*&            !
                     &(dcos(SPI)**2)*dsin(SPI)*1000.d0                   !
                  ENDIF
               ENDIF
            ENDIF
            IF (KODSM==4) THEN
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                  IF (PTN>0.d0) THEN                                    !
                     AMPLW1(IW)=3*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*&  !
                     &dcos(SPI)*dsin(SPI)*1000.d0                         !
                  ENDIF                                                 !
                  IF (PTN<0.d0) THEN                                    !
                     AMPLW1(IW)=3*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*&  !
                     &dcos(SPI)*dsin(SPI)*1000.d0                         !
                  ENDIF                                                 !
               ENDIF                                                 !
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
                  IF (PTN>0) THEN
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*&  !
                     &HS(JG)*(5*dsin(SPI)*dsin(SPI)-1)*1000.d0                !
                  ENDIF                                                      !
                  IF (PTN<0) THEN
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*&  !
                     &HS(JG)*(5*dsin(SPI)*dsin(SPI)-1)*1000.d0                 !
                  ENDIF                                                      !
               ENDIF                                                      !
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                  AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000.d0
               ENDIF
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)**3                                      !
                  IF (PTN>0) THEN                                       !
                     AMPLW1(IW)=3*D1/GE*AMPLW(IW)*HS(JG)*&            !
                     &(dcos(SPI)**2)*1000.d0                               !
                  ENDIF                                                 !
                  IF (PTN<0) THEN                                       !
                     AMPLW1(IW)=3*D1/GE*AMPLW(IW)*HS(JG)*&            !
                     &(dcos(SPI)**2)*1000.d0                              !
                  ENDIF
               ENDIF
            ENDIF
         ENDIF
         IF (DEGREE(IW)<2 .or. DEGREE(IW)>3) THEN
            AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000.d0
         endif
!                if (mod(jj,10).eq.1.and.iw.eq.900)
!                if (mod(jj,10).eq.1.and.jg.eq.9)
!    1               write (lp,"(i4,6f10.4)")
!    2                iw,tm/dvapi*24.d0,amplw(iw),bodyw(iw),
!    3                fazshift(jg)*57.29578,dc*57.29578
!    3                fazew(iw),freqw(iw),dc*57.29578
         IF (KODSM==5) THEN
            IF (DEGREE(IW)==2) THEN
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !check
                  PTN=0.d0                                                   !
                  PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                            !
                  IF (PTN>0.d0) THEN                                         !
                     AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*3.d0*dsin(SPI)*&    !
                     &dcos(SPI)*1000000000.d0                                        !
                  ENDIF                                                      !
                  IF (PTN<0.d0) THEN                                         !
                     AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*3.d0*dsin(SPI)*&    !
                     &dcos(SPI)*1000000000.d0                                         !
                  ENDIF                                                      !
               ENDIF                                                      !
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !check
                  AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*dsin(2.d0*SPI)*&
                  &1000000000.d0
               ENDIF                                                      !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !check
                  PTN=0.d0                                                !
                  PTN=dsin(SPI)*dcos(SPI)
                  l_str=0.d0                                 !
                  IF (PTN>0.d0) THEN                                      !
                     AMPLW1(IW)=2*D1/(rspi*gspi)*AMPLW(IW)*(HS(JG)*&
                     &dcos(2*SPI)-l_str)*1000000000.d0                                     !
                  ENDIF                                                   !
                  IF (PTN<0.d0) THEN                                      !
                     AMPLW1(IW)=2*D1/(rspi*gspi)*AMPLW(IW)*(HS(JG)*&
                     &dcos(2*SPI)-l_str)*1000000000.d0
                  ENDIF                                                   !
               ENDIF
            ENDIF
            IF (DEGREE(IW)==3) THEN
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                  IF (PTN>0.d0) THEN                                    !
                     AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                     &HS(JG)*dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*&
                     &1000000000.d0
                  ENDIF                                                 !
                  IF (PTN<0.d0) THEN                                    !
                     AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&   !
                     &HS(JG)*dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*&
                     &1000000000.d0
                  ENDIF                                                         !
               ENDIF                                                         !
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
                  IF (PTN>0.d0) THEN
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                     &HS(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*&  !
                     &dcos(SPI)+1)*1000000000.d0                                 !
                  ENDIF                                                 !
                  IF (PTN<0.d0) THEN
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                     &HS(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*&  !
                     &dcos(SPI)+1)*1000000000.d0                                     !
                  ENDIF                                                      !
               ENDIF                                                      !
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !check
                  PTN=0.d0                                              !
                  PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   !
                  IF (PTN>0.d0) THEN                                    !
                     AMPLW1(IW)=(5**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*&    !
                     &(7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*&
                     &1000000000.d0 !
                  ENDIF                                                      !
                  IF (PTN<0.d0) THEN                                         !
                     AMPLW1(IW)=(5**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*&    !
                     &(7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*&
                     &1000000000.d0 !
                  ENDIF                                                      !
               ENDIF
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)**3                                      !
                  IF (PTN>0) THEN                                       !
                     AMPLW1(IW)=3*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*&            !
                     &(dcos(SPI)**2)*dsin(SPI)*1000000000.d0                    !
                  ENDIF                                                 !
                  IF (PTN<0) THEN                                       !
                     AMPLW1(IW)=3*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*&            !
                     &(dcos(SPI)**2)*dsin(SPI)*1000000000.d0                     !
                  ENDIF
               ENDIF
            ENDIF
         ENDIF
         IF (KODSM==6) THEN
            IF (DEGREE(IW)==2) THEN
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                  AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000000000.d0
               ENDIF
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !check
                  AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*2*dcos(SPI)*&
                  &1000000000.d0
               ENDIF                                                   !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !check
                  PTN=0.d0                                                !
                  PTN=dsin(SPI)*dcos(SPI)                                 !
                  IF (PTN>0.d0) THEN                                      !
                     AMPLW1(IW)=2*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(SPI)*&
                     &1000000000.d0
                  ENDIF                                                   !
                  IF (PTN<0.d0) THEN                                      !
                     AMPLW1(IW)=2*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(SPI)*&
                     &1000000000.d0
                  ENDIF                                                   !
               ENDIF
            ENDIF
            IF (DEGREE(IW)==3) THEN
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                  IF (PTN>0.d0) THEN                                    !
                     AMPLW1(IW)=3*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*&  !
                     &dcos(SPI)*dsin(SPI)*1000000000.d0                         !
                  ENDIF                                                 !
                  IF (PTN<0.d0) THEN                                    !
                     AMPLW1(IW)=3*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*&  !
                     &dcos(SPI)*dsin(SPI)*1000000000.d0                          !
                  ENDIF                                                 !
               ENDIF                                                 !
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
                  IF (PTN>0) THEN
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                     &HS(JG)*(5*dsin(SPI)*dsin(SPI)-1)*1000000000.d0                !
                  ENDIF                                                      !
                  IF (PTN<0) THEN
                     AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                     &HS(JG)*(5*dsin(SPI)*dsin(SPI)-1)*1000000000.d0                 !
                  ENDIF                                                      !
               ENDIF                                                      !
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                  AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000000000.d0
               ENDIF
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                  PTN=0.d0                                              !
                  PTN=dcos(SPI)**3                                      !
                  IF (PTN>0) THEN                                       !
                     AMPLW1(IW)=3*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*&            !
                     &(dcos(SPI)**2)*1000000000.d0                               !
                  ENDIF                                                 !
                  IF (PTN<0) THEN                                       !
                     AMPLW1(IW)=3*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*&            !
                     &(dcos(SPI)**2)*1000000000.d0                               !
                  ENDIF
               ENDIF
            ENDIF
         ENDIF
      END DO
   END DO
ENDIF

CALL INLISP (FILNAM(1),IYC,NW,AMPLW,AMPLW1,FREQW,BODYW,FAZSM,&
NGR,NAMEGR,AMPFACTOR,FAZSHIFT,N1,N2,FAZSHIFT1,&
NWOCN,NAMEWAV,AMPOCN,FAZOCN,NUMROCN,&
CUNIT,MGRW,MOUT,LP,HSM,mp,ioss,mgr,AMPFACTOROC,FAZSHIFTOC,KODSM)
IF (OCNOUT.EQ.'N')  WRITE (MOUT,"(/20X,'BODY')")
IF (OCNOUT.EQ.'Y')  WRITE (MOUT,"(/A45)")  SAPKA
WRITE (MOUT,"('C',44('*'))")
WRITE (MOUT,"(A12,3X,3F10.3)")  station_name,R1
WRITE (MOUT,"('77777777',12X,'0.000')")
WRITE (LP,85)  CMOMINIT,JDINIT,DTA0
85 FORMAT (/' START   ',A14/' JULIAN DATE',F15.4,' Correction to UTC',F9.2,' s'/)
IYC   = 30
IYTIM = IYC
!*  SARDTEXT = 'Computing and Writing '//FILNAM(3)
!*  CALL SARDINIT (IXS1,IYC,IYS1,IXSIZE,IYSIZE,L0,NRES,SARDTEXT,L10,KOLOR,YPERONEI,XPERONEJ)
TIM = TIMSTA - STEP
JJ  = 0
NUMB=0

if (allocated(prdata)) deallocate(prdata)
if (allocated(date_time)) deallocate(date_time)

allocate(date_time(nres, 6))

if (ocnout .eq. 'Y') then
   allocate(prdata(nres, 3))
else
   allocate(prdata(nres, 1))
end if

prdata = 0.d0

DO
   JJ = JJ + 1
   IF (JJ > NRES)  EXIT
   TIM = TIM + STEP
   CALL TIMCH (TIM,CHARN,CMOM,DENMES)
   IF (CMOM(1:9) > YYYYMMDD) CALL UTC2TDT (CMOM(1:9),DTA,YYYYMMDD,MUTC,LP, common_files_path)
! if strong to Wentzel (correction DTA see only at begin of block) it will be:
!       IF (jj.eq.1)  call etmutc (jd,dta,tjmutc,outall,lp)
! and this case for Turine from 1990 0101 to end of correction table (1999 0101),
! i.e. in 9 years accumulates difference with PREDICT at gravity approximate 0.05 uGal
   CALL CMOMJDAY (CMOM,JD,LP)
   TM = (JD - JDINIT + (DTA-DTA0)/86400.d0) *DVAPI
!                day       seconds ---> day
   TIDEBODY = 0.d0
   TIDEOCN  = 0.d0
   TIDE = 0.d0
!  if (jj.eq.1. and.ic.ne.9) write (lp,*) 'N        TM        A        B       Fazew     Freq   fase*rad'
   IF (KODSM==0) THEN
      DO  JG=1,NGR
!                  if (jj.eq.1) write (lp,"(i5,f10.5)") jg,ampfactor(jg)
         TIDEGR = 0.d0
         NSTA   = N1(JG)
         NFIN   = N2(JG)
         DO  IW=NSTA,NFIN
            DC     = FREQW(IW)*TM + FAZEW(IW) + FAZSHIFTOC(JG)   ! wave phase
            TIDEGR = TIDEGR + AMPLW(IW)*BODYW(IW)*dcos(DC)
!*       TIDEGR = TIDEGR + AMPLW(IW)*BODYW(IW)
         END DO
!*	numb=numb+1
!*	 if (jj==2) write (77777, *) numb,TIDEGR
!                if (mod(jj,10).eq.1.and.iw.eq.900)
!                if (mod(jj,10).eq.1.and.jg.eq.9)
!    1               write (lp,"(i4,6f10.4)")
!    2                iw,tm/dvapi*24.d0,amplw(iw),bodyw(iw),
!    3                fazshift(jg)*57.29578,dc*57.29578
!    3                fazew(iw),freqw(iw),dc*57.29578
         TIDEBODY = TIDEBODY + TIDEGR*AMPFACTOROC(JG)
      END DO
      TIDE = TIDEBODY
      TIDE1=TIDEBODY
      IF (OCNOUT.EQ.'Y') THEN
         DO  JG=1,NWOCN
            IW = NUMROCN(JG)
            DC = FREQW(IW)*TM + FAZEW(IW) + FAZOCN(JG)   ! wave phase
            TIDEOCN = TIDEOCN + dcos(DC)*AMPOCN(JG)
!  if (mod(jj,10).eq.1.and.iw.eq.900) write(lp,"(i4,6f10.4)") iw,tm/dvapi*24.d0,dc*57.29578
         END DO
         TIDE = TIDE + TIDEOCN
      END IF
!        IF (COMP.EQ.'1')  TIDE = -TIDE
      TOUT = (TIM-TIM0) / 86400000.d0
      CMOM = CMOM(1:4)//CMOM(6:14)//CMOM(16:17)

      read(cmom(1:4), *) date_time(jj, 1)
      read(cmom(5:6), *) date_time(jj, 2)
      read(cmom(7:8), *) date_time(jj, 3)
      read(cmom(10:11), *) date_time(jj, 4)
      read(cmom(12:13), *) date_time(jj, 5)
      read(cmom(14:15), *) date_time(jj, 6)

      prdata(jj, 1) = tide

      IF (OCNOUT.EQ.'Y') THEN
!          WRITE (MOUT,"(A15,3(1X,F9.3))")  CMOM,TIDE,TIDEBODY,TIDEOCN
         prdata(jj, 2) = tidebody
         prdata(jj, 3) = tideocn
         WRITE (MOUT,"(A15,3(1X,F9.3))")  CMOM,TIDE,TIDE1,TIDEOCN
      ELSE
         WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE
      END IF
   ELSE
!*      SPI=(latitude*DVAPI)/360.d0
!*	rspi=6371000.d0*(1.d0+0.00335282*(1/3-sin(spi)*sin(spi)))
!*	gspi=9.79828685*(1.d0+0.0053024*sin(spi)*sin(spi))
      DO  JG=1,NGR
!                  if (jj.eq.1) write (lp,"(i5,f10.5)") jg,ampfactor(jg)
         TIDEGR = 0.d0
         TIDEGRS = 0.d0
         NSTA   = N1(JG)
         NFIN   = N2(JG)
         FAZS=FAZSM(JG)
         DO  IW=NSTA,NFIN
            DC     = FREQW(IW)*TM + FAZEW(IW) + FAZSHIFT1(JG)   ! wave phase
            TIDEGR = TIDEGR + AMPLW(IW)*BODYW(IW)*dcos(DC)
            IF (KODSM < 2) THEN
               TIDEGRS=0.d0
            endif
            IF (DEGREE(IW)==2) THEN
               IF (KODSM==2) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN   ! check
                     PTN=0.d0
                     hh=0.00016
                     pi=dvapi/2                                       !
                     PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                 !
                     IF (PTN>=0.d0) THEN                             !
                        TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*&       !
                        &(1.5*dsin(SPI)*dsin(SPI)-0.5+((4*pi/5)**(1.0/2.0)*hh))*&
                        &dcos(DC)
                     ENDIF                                           !
                     IF (PTN<0.d0) THEN                              !
                        TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*&       !
                        &(1.5*dsin(SPI)*dsin(SPI)-0.5+((4*pi/5)**(1.0/2.0)*hh))*&
                        &dcos(DC)
                     ENDIF                                           !
                  ENDIF
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN      !  check
                     TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*dcos(SPI)*& !
                     &dcos(SPI)*dcos(DC)                                 !
                  ENDIF                                              !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN           !check
                     PTN=0.d0                                                    !
                     PTN=dsin(SPI)*dcos(SPI)                                     !
                     IF (PTN>0.d0) THEN                                          !
                        TIDEGRS=TIDEGRS+2*D1/GE*AMPLW(IW)*HSM(JG)*dsin(SPI)*dcos(SPI)*& !
                        &dcos(DC)                                                     !
                     ENDIF                                                        !
                     IF (PTN<0.d0) THEN                                           !
                        TIDEGRS=TIDEGRS-2*D1/GE*AMPLW(IW)*HSM(JG)*dsin(SPI)*dcos(SPI)*& !
                        &dcos(DC)                                                     !
                     ENDIF                                                        !
                  ENDIF                                                        !
               ENDIF
               IF (KODSM==3) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !check
                     PTN=0.d0                                                   !
                     PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                            !
                     IF (PTN>0.d0) THEN                                         !
                        TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*3.d0*dsin(SPI)*&    !
                        &dcos(SPI)*dcos(DC)                                         !
                     ENDIF                                                      !
                     IF (PTN<0.d0) THEN                                         !
                        TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*3.d0*dsin(SPI)*&    !
                        &dcos(SPI)*dcos(DC)                                         !
                     ENDIF                                                      !
                  ENDIF                                                      !
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !check
                     TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*dsin(2.d0*SPI)*&    !
                     &dcos(DC)                                                   !
                  ENDIF                                                      !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !check
                     PTN=0.d0                                                !
                     PTN=dsin(SPI)*dcos(SPI)
                     l_str=0.00064                                 !
                     IF (PTN>0.d0) THEN                                      !
                        TIDEGRS=TIDEGRS+2*D1/GE*AMPLW(IW)*(HSM(JG)*dcos(2*SPI)-l_str)*&
                        &dcos(DC)                                                !
                     ENDIF                                                   !
                     IF (PTN<0.d0) THEN                                      !
                        TIDEGRS=TIDEGRS-2*D1/GE*AMPLW(IW)*(HSM(JG)*dcos(2*SPI)-l_str)*&  !
                        &dcos(DC)                                                !
                     ENDIF                                                   !
                  ENDIF                                                   !
               ENDIF
               IF (KODSM==4) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                     TIDEGRS=TIDEGRS
                  ENDIF
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !check
                     TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*2*dcos(SPI)*dsin(DC) !
                  ENDIF                                                   !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !check
                     PTN=0.d0                                                !
                     PTN=dsin(SPI)*dcos(SPI)                                 !
                     IF (PTN>0.d0) THEN                                      !
                        TIDEGRS=TIDEGRS-2*D1/GE*AMPLW(IW)*HSM(JG)*dsin(SPI)*&    !
                        &dsin(DC)                                                !
                     ENDIF                                                   !
                     IF (PTN<0.d0) THEN                                      !
                        TIDEGRS=TIDEGRS+2*D1/GE*AMPLW(IW)*HSM(JG)*dsin(SPI)*&    !
                        &dsin(DC)                                                !
                     ENDIF                                                   !
                  ENDIF                                                   !
               ENDIF
            ENDIF
            IF (DEGREE(IW)==3) THEN
               IF (KODSM==2) THEN
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN     !check
                     PTN=0.d0                                                  !
                     PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)                   !
                     IF (PTN>0.d0) THEN                                        !
                        TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*& !
                        &HSM(JG)*dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)*dcos(DC)      !
                     ENDIF                                                     !
                     IF (PTN<0.d0) THEN                                        !
                        TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*& !
                        &HSM(JG)*dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)*dcos(DC)      !
                     ENDIF                                                     !
                  ENDIF                                                     !
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                     IF (PTN>0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS+1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*&  !
                        &dcos(SPI)*dcos(SPI)*dsin(SPI)*dcos(DC)                !
                     ENDIF                                                 !
                     IF (PTN<0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS-1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*& !
                        &dcos(SPI)*dcos(SPI)*dsin(SPI)*dcos(DC)                !
                     ENDIF                                                 !
                  ENDIF                                                 !
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !check
                     PTN=0.d0                                              !
                     PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   !
                     IF (PTN>0) THEN                                       !
                        TIDEGRS=TIDEGRS+(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*& !
!     1 (2.5*(dsin(SPI)**3)-1.5*dsin(SPI))*dcos(DC)
                        &(2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI))*dcos(DC) !
                     ENDIF                                                 !
                     IF (PTN<0) THEN                                       !
                        TIDEGRS=TIDEGRS-(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*& !
!     1 (2.5*(dsin(SPI)**3)-1.5*dsin(SPI))*dcos(DC)
                        &(2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI))*dcos(DC) !
                     ENDIF                                                 !
                  ENDIF
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)**3                                      !
                     IF (PTN>0) THEN                                       !
                        TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*(dcos(SPI)**3)*&  !
                        &dcos(DC)                                              !
                     ENDIF                                                 !
                     IF (PTN<0) THEN                                       !
                        TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*(dcos(SPI)**3)*&  !
                        &dcos(DC)                                              !
                     ENDIF
                  ENDIF
               ENDIF
               IF (KODSM==3) THEN
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                     IF (PTN>0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS+1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*&  !
                        &dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*dcos(DC) !
                     ENDIF                                                 !
                     IF (PTN<0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS-1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*&   !
                        &dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*dcos(DC)!
                     ENDIF                                                         !
                  ENDIF                                                         !
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
                     IF (PTN>0.d0) THEN
                        TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*&  !
                        &HSM(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*&  !
                        &dcos(SPI)+1)*dcos(DC)                                 !
                     ENDIF                                                 !
                     IF (PTN<0.d0) THEN
                        TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*&  !
                        &HSM(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*&  !
                        &dcos(SPI)+1)*dcos(DC)                                      !
                     ENDIF                                                      !
                  ENDIF                                                      !
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !check
                     PTN=0.d0                                              !
                     PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   !
                     IF (PTN>0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS+(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*&    !
                        &(7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*dcos(DC) !
                     ENDIF                                                      !
                     IF (PTN<0.d0) THEN                                         !
                        TIDEGRS=TIDEGRS-(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*&    !
                        &(7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*dcos(DC) !
                     ENDIF                                                      !
                  ENDIF
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)**3                                      !
                     IF (PTN>0) THEN                                       !
                        TIDEGRS=TIDEGRS-3*D1/GE*AMPLW(IW)*HSM(JG)*&            !
                        &(dcos(SPI)**2)*dsin(SPI)*dcos(DC)                     !
                     ENDIF                                                 !
                     IF (PTN<0) THEN                                       !
                        TIDEGRS=TIDEGRS+3*D1/GE*AMPLW(IW)*HSM(JG)*&            !
                        &(dcos(SPI)**2)*dsin(SPI)*dcos(DC)                     !
                     ENDIF
                  ENDIF
               ENDIF
               IF (KODSM==4) THEN
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                     IF (PTN>0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS-3*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*&  !
                        &dcos(SPI)*dsin(SPI)*dsin(DC)                          !
                     ENDIF                                                 !
                     IF (PTN<0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS+3*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*&  !
                        &dcos(SPI)*dsin(SPI)*dsin(DC)                          !
                     ENDIF                                                 !
                  ENDIF                                                 !
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
                     IF (PTN>0) THEN
                        TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*&  !
                        &HSM(JG)*(5*dsin(SPI)*dsin(SPI)-1)*dsin(DC)                 !
                     ENDIF                                                      !
                     IF (PTN<0) THEN
                        TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*&  !
                        &HSM(JG)*(5*dsin(SPI)*dsin(SPI)-1)*dsin(DC)                 !
                     ENDIF                                                      !
                  ENDIF                                                      !
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                     TIDEGRS=TIDEGRS
                  ENDIF
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)**3                                      !
                     IF (PTN>0) THEN                                       !
                        TIDEGRS=TIDEGRS-3*D1/GE*AMPLW(IW)*HSM(JG)*&            !
                        &(dcos(SPI)**2)*dsin(DC)                               !
                     ENDIF                                                 !
                     IF (PTN<0) THEN                                       !
                        TIDEGRS=TIDEGRS+3*D1/GE*AMPLW(IW)*HSM(JG)*&            !
                        &(dcos(SPI)**2)*dsin(DC)                               !
                     ENDIF
                  ENDIF
               ENDIF
            ENDIF
            IF (DEGREE(IW)<2 .or. DEGREE(IW)>3) THEN
               TIDEGRS=TIDEGRS
            endif
!                if (mod(jj,10).eq.1.and.iw.eq.900)
!                if (mod(jj,10).eq.1.and.jg.eq.9)
!    1               write (lp,"(i4,6f10.4)")
!    2                iw,tm/dvapi*24.d0,amplw(iw),bodyw(iw),
!    3                fazshift(jg)*57.29578,dc*57.29578
!    3                fazew(iw),freqw(iw),dc*57.29578
            IF (KODSM==5) THEN
               IF (DEGREE(IW)==2) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !check
                     PTN=0.d0                                                   !
                     PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                            !
                     IF (PTN>0.d0) THEN                                         !
                        TIDEGRS=TIDEGRS+D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*3.d0*dsin(SPI)*&    !
                        &dcos(SPI)*dcos(DC)                                         !
                     ENDIF                                                      !
                     IF (PTN<0.d0) THEN                                         !
                        TIDEGRS=TIDEGRS-D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*3.d0*dsin(SPI)*&    !
                        &dcos(SPI)*dcos(DC)                                         !
                     ENDIF                                                      !
                  ENDIF                                                      !
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !check
                     TIDEGRS=TIDEGRS-D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(2.d0*SPI)*&    !
                     &dcos(DC)                                                   !
                  ENDIF                                                      !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !check
                     PTN=0.d0                                                !
                     PTN=dsin(SPI)*dcos(SPI)
                     l_str=0.d0                                 !
                     IF (PTN>0.d0) THEN                                      !
                        TIDEGRS=TIDEGRS+2*D1/(rspi*gspi)*AMPLW(IW)*(HSM(JG)*&
                        &dcos(2*SPI)-l_str)*dcos(DC)                                       !
                     ENDIF                                                   !
                     IF (PTN<0.d0) THEN                                      !
                        TIDEGRS=TIDEGRS-2*D1/(rspi*gspi)*AMPLW(IW)*(HSM(JG)*&
                        &dcos(2*SPI)-l_str)*dcos(DC)
                     ENDIF                                                   !
                  ENDIF
               ENDIF
               IF (DEGREE(IW)==3) THEN
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                     PTN=0.D0                                              !
                     PTN=DCOS(SPI)*DCOS(SPI)*DSIN(SPI)                     !
                     IF (PTN>0.D0) THEN                                    !
                        TIDEGRS=TIDEGRS+1.5*(3**(1.0/2.0))*D1/(RSPI*GSPI)*AMPLW(IW)*&  !
                        &HSM(JG)*DCOS(SPI)*(DCOS(SPI)*DCOS(SPI)-2*DSIN(SPI)*DSIN(SPI))*&
                        &DCOS(DC) !
                     ENDIF                                                 !
                     IF (PTN<0.D0) THEN                                    !
                        TIDEGRS=TIDEGRS-1.5*(3**(1.0/2.0))*D1/(RSPI*GSPI)*AMPLW(IW)*&   !
                        &HSM(JG)*DCOS(SPI)*(DCOS(SPI)*DCOS(SPI)-2*DSIN(SPI)*DSIN(SPI))*&
                        &DCOS(DC)!
                     ENDIF                                                         !
                  ENDIF                                                         !
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
                     IF (PTN>0.d0) THEN
                        TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                        &HSM(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*&  !
                        &dcos(SPI)+1)*dcos(DC)                                 !
                     ENDIF                                                 !
                     IF (PTN<0.d0) THEN
                        TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                        &HSM(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*&  !
                        &dcos(SPI)+1)*dcos(DC)                                      !
                     ENDIF                                                      !
                  ENDIF                                                      !
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !check
                     PTN=0.d0                                              !
                     PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   !
                     IF (PTN>0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS+(5**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*&    !
                        &(7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*dcos(DC) !
                     ENDIF                                                      !
                     IF (PTN<0.d0) THEN                                         !
                        TIDEGRS=TIDEGRS-(5**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*&    !
                        &(7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*dcos(DC) !
                     ENDIF                                                      !
                  ENDIF
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)**3                                      !
                     IF (PTN>0) THEN                                       !
                        TIDEGRS=TIDEGRS-3*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*&            !
                        &(dcos(SPI)**2)*dsin(SPI)*dcos(DC)                     !
                     ENDIF                                                 !
                     IF (PTN<0) THEN                                       !
                        TIDEGRS=TIDEGRS+3*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*&            !
                        &(dcos(SPI)**2)*dsin(SPI)*dcos(DC)                     !
                     ENDIF
                  ENDIF
               ENDIF
            ENDIF
            IF (KODSM==6) THEN
               IF (DEGREE(IW)==2) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                     TIDEGRS=TIDEGRS
                  ENDIF
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !check
                     TIDEGRS=TIDEGRS-D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*2*dcos(SPI)*&
                     &dsin(DC) !
                  ENDIF                                                   !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !check
                     PTN=0.d0                                                !
                     PTN=dsin(SPI)*dcos(SPI)                                 !
                     IF (PTN>0.d0) THEN                                      !
                        TIDEGRS=TIDEGRS-2*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(SPI)*&    !
                        &dsin(DC)                                                !
                     ENDIF                                                   !
                     IF (PTN<0.d0) THEN                                      !
                        TIDEGRS=TIDEGRS+2*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(SPI)*&    !
                        &dsin(DC)                                                !
                     ENDIF                                                   !
                  ENDIF
               ENDIF
               IF (DEGREE(IW)==3) THEN
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
                     IF (PTN>0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS-3*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*&  !
                        &dcos(SPI)*dsin(SPI)*dsin(DC)                          !
                     ENDIF                                                 !
                     IF (PTN<0.d0) THEN                                    !
                        TIDEGRS=TIDEGRS+3*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*&  !
                        &dcos(SPI)*dsin(SPI)*dsin(DC)                          !
                     ENDIF                                                 !
                  ENDIF                                                 !
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
                     IF (PTN>0) THEN
                        TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                        &HSM(JG)*(5*dsin(SPI)*dsin(SPI)-1)*dsin(DC)                 !
                     ENDIF                                                      !
                     IF (PTN<0) THEN
                        TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*&  !
                        &HSM(JG)*(5*dsin(SPI)*dsin(SPI)-1)*dsin(DC)                 !
                     ENDIF                                                      !
                  ENDIF                                                      !
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                     TIDEGRS=TIDEGRS
                  ENDIF
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !check
                     PTN=0.d0                                              !
                     PTN=dcos(SPI)**3                                      !
                     IF (PTN>0) THEN                                       !
                        TIDEGRS=TIDEGRS-3*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*&            !
                        &(dcos(SPI)**2)*dsin(DC)                               !
                     ENDIF                                                 !
                     IF (PTN<0) THEN                                       !
                        TIDEGRS=TIDEGRS+3*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*&            !
                        &(dcos(SPI)**2)*dsin(DC)                               !
                     ENDIF
                  ENDIF
               ENDIF
            ENDIF
            IF (KODSM==7) THEN
               IF (DEGREE(IW)==2) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
!*	      if (spi .ge. -0.6154797 .and. spi .le. 0.6154797) then
!*              TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dcos(dc)
!*            else
                     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
!*            endif
                  ENDIF
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
               ENDIF
               IF (DEGREE(IW)==3) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                  ENDIF
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
               ENDIF
            ENDIF
            IF (KODSM==8) THEN
!*	 if (SPI .GE. -0.8903361 .AND. SPI .LE. 0.8903361) THEN
!*	  IF (DEGREE(IW)==2) THEN
!*            IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
!*	        TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
!*	      endif
!*	  ENDIF
!*       ELSE
               IF (DEGREE(IW)==2) THEN
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
                     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                  ENDIF
!*	  ENDIF
               ENDIF
               IF (DEGREE(IW)==2) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
                     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                  ENDIF
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
               ENDIF
               IF (DEGREE(IW)==3) THEN
                  IF (FAZS .GE. 0.D0 .AND. FAZS .LE. 0.25) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF

                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                  ENDIF
               ENDIF
            ENDIF
            IF (KODSM==9) THEN
               IF (DEGREE(IW)==2) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
!*	      TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DSIN(DC)
                  ENDIF
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
!*	     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DCOS(DC)
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DSIN(DC)
                  ENDIF
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
!*	      if (spi .ge. 0) then
!*	         TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                     TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dsin(dc)
!*	      else
!*	         TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dcos(dc)
!*	TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dsin(dc)
!*	      endif
                  ENDIF
               ENDIF
               IF (DEGREE(IW)==3) THEN
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
!*	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dsin(dc)
                  ENDIF
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
!*	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DSIN(DC)
                  ENDIF
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
!*	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                     TIDEGRS=TIDEGRS+CONDEF*AMPLW(IW)*HSM(JG)*DSIN(DC)
                  ENDIF
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN
!*	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
                     TIDEGRS=TIDEGRS-CONDEF*AMPLW(IW)*HSM(JG)*DSIN(DC)
                  ENDIF
               ENDIF
            ENDIF
         END DO
         IF(KODSM==2 .OR. KODSM==3 .OR. KODSM==4) TIDEBODY=TIDEBODY+TIDEGRS*1000.d0
         IF(KODSM==5 .OR. KODSM==6) TIDEBODY=TIDEBODY+TIDEGRS*1000000000.d0
         IF(KODSM==7 .OR. KODSM==8 .OR. KODSM==9) TIDEBODY=TIDEBODY+TIDEGRS
!	ELSE
!          TIDEBODY = TIDEBODY + TIDEGR*AMPFACTOR(JG)
!	ENDIF
!                        write (lp,*) ' '
      END DO
      TIDE =(-1)* TIDEBODY
      TIDEBODY=TIDE
      IF (OCNOUT.EQ.'Y') THEN
         DO  JG=1,NWOCN
            IW = NUMROCN(JG)
            DC = FREQW(IW)*TM + FAZEW(IW) + FAZOCN(JG)   ! wave phase
            TIDEOCN = TIDEOCN + dcos(DC)*AMPOCN(JG)
!                if (mod(jj,10).eq.1.and.iw.eq.900) write
!    1               (lp,"(i4,6f10.4)") iw,tm/dvapi*24.d0,
!    2                dc*57.29578
         END DO
         TIDE = TIDE + TIDEOCN
      END IF
!        IF (COMP.EQ.'1')  TIDE = -TIDE
      TOUT = (TIM-TIM0) / 86400000.d0
      CMOM = CMOM(1:4)//CMOM(6:14)//CMOM(16:17)

      read(cmom(1:4), *) date_time(jj, 1)
      read(cmom(5:6), *) date_time(jj, 2)
      read(cmom(7:8), *) date_time(jj, 3)
      read(cmom(10:11), *) date_time(jj, 4)
      read(cmom(12:13), *) date_time(jj, 5)
      read(cmom(14:15), *) date_time(jj, 6)

      prdata(jj, 1) = tide

      IF (OCNOUT.EQ.'Y') THEN
         prdata(jj, 2) = tidebody
         prdata(jj, 2) = tideocn
         WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE,TIDEBODY,TIDEOCN
      ELSE
         WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE
      END IF
   ENDIF
!*      IF (mod(JJ,60).EQ.1)
!*     1      CALL SARDTIME (JJ,IXS1,IYS1,IYC,IXSIZE,IYSIZE,KOLOR,
!*     2                     YPERONEI,XPERONEJ,
!*     3                     IDUMMY4,CHART,TIM,IXTEXT,IYTIM)
END DO
!*      CALL SARDTIME (NRES,IXS1,IYS1,IYC,IXSIZE,IYSIZE,KOLOR,
!*     1               YPERONEI,XPERONEJ,IDUMMY4,CHART,TIM,IXTEXT,IYTIM)
WRITE  (MOUT,"('99999999')")
WRITE  (MOUT,"('88888888')")
ENDFILE(MOUT)
CLOSE  (MOUT)
ENDFILE(LP)
CLOSE  (LP)
CLOSE(MGRW)
CLOSE(4,STATUS='delete')
CLOSE(MG,STATUS='delete')
CLOSE(MGR,STATUS='delete')
CLOSE(MP,STATUS='delete')
CLOSE(AW,STATUS='delete')
CLOSE(AWS,STATUS='delete')
CLOSE(MPPR,STATUS='delete')
CLOSE(MGRWW,STATUS='DELETE')
IF (OCNOUT.EQ.'Y')DEALLOCATE (NAMEWAV, NUMROCN, FAZOCN, AMPOCN, STAT=IERR)
DEALLOCATE (NAMEGR, N2, N1, FAZSHIFT, AMPFACTOR, STAT=IERR)

end subroutine prolet

SUBROUTINE BEGIN (filini, FILNAM,&   !
                  station_name,&
                  latitude,&
                  longitude,&
                  HEIGHT,&
                  INITIM,&
                  DLIT,&
                  ISTEP,&
                  OCNOUT,&
                  KOD,&
                  grw_filename,&
                  CMOMINIT,& !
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

   ! INTERFACE
   !    FUNCTION SUFFIX (FILNAM,SUFF)
   !       CHARACTER(1000) :: SUFFIX
   !       CHARACTER*(*) FILNAM
   !       CHARACTER*(*) SUFF
   !    END FUNCTION
   ! END INTERFACE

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
   REAL(8), INTENT(OUT)        :: latitude,&   !
                                  longitude,&   !
                                  DLIT,&     !
                                  STEP       !
   REAL(4)                     :: HEIGHT     !
   CHARACTER(*), INTENT(IN)    :: grw_filename !
   CHARACTER(*), dimension(4)  :: FILNAM     !
   CHARACTER(*), INTENT(INOUT) :: station_name,&    !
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
   character(1000) :: filini
   CHARACTER(70), ALLOCATABLE, DIMENSION(:) :: ECHO
   LOGICAL(4)     :: EDITLI(12),&
                     ! EXITLI,&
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
   ! READ (CMOMINIT, "(I4,2(1X,2I2))") INITIM
   EDITLI(10) = .FALSE.
   ISTEP = INT(STEP)

   ! OPEN (KANAL, FILE = filini, ACTION = 'READ', STATUS = 'OLD')
   ! DO I = 1, 4
      ! READ (KANAL, '(a)') FILNAM(I)
   ! END DO
   ! READ (KANAL, *) station_name, latitude, longitude, HEIGHT
   ! READ (KANAL, *) INITIM, DLIT, ISTEP, OCNOUT, KOD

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
      WRITE (ECHO(1), "('POINT',A36)")         station_name
      WRITE (ECHO(2), "('Latitude',F29.5)")    latitude
      WRITE (ECHO(3), "('Longitude',F28.5)")   longitude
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
   ARGUM = station_name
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
   WRITE (KANAL, 25) FILNAM, station_name, latitude, longitude, HEIGHT, INITIM, DLIT, ISTEP, OCNOUT, KOD
   CLOSE (KANAL)
   IYC = 0
   ! CALL CLEADOWN (IYC)
   ISTEP = ISTEP * 60               ! sec
   STEP  = ISTEP * 1000.d0          ! millisec
   CALL READGRWOPIS (FILNAM(1), MAXGR, NGR, LINE, MGRW, MOUT)
   IF (OCNOUT .EQ. 'Y') CALL READGRWOPIS (FILNAM(1), MAXOCN, NWOCN, LINE, MGRW, -MOUT)
   RETURN
END SUBROUTINE BEGIN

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
   INTEGER(4) ::    JD45, IVREM,  IH, MINUT, ISEC, IERR, L0=0, L47=47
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
! Arguments CMOMUTC are for DTY that have the step 1 s.
! So we get Delta_T from array DTY with error no more 1 s.
!     USE MSFLIB
   Implicit none
   INTEGER(4) :: MUTC, LP,  NTAB, L, IERR, L39=39
   REAL(8) ::   DTY(1000), DTA
   CHARACTER(2) ::  CMES, CDEN
   CHARACTER(4) ::  CGOD
   CHARACTER(5) ::  CHERR
   character(1000) :: FILTIM
   CHARACTER(39) :: DIAGN
   CHARACTER(9) ::  CMOM, YYYYMMDD,  CMOMUTC(1000)
   character(*) :: common_files_path
   LOGICAL(4) ::    FIRST, FIRSTWR

   CGOD=' '
   CHERR='ERROR'
   FILTIM=trim(common_files_path)//'Delta_T.dat'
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
         IF (CGOD.EQ.'C***')  EXIT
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

SUBROUTINE CMOMJDAY (CMOM,DJ,LP)
! Moment CMOM ----> Julian day DJ
   Implicit none
   INTEGER(4) ::    LP,  L53=53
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

SUBROUTINE ETPOTA (MODEL,DLAT,DLON,HEIGHT,GRAV,AZ,&
IC,CMOMINIT,JDINIT,DTA,NWAV,IW,AMPLW,FREQW,FAZEW,BODYW,PRWAVE,CUNIT,&
OUTALL,IUN4,IUN14,LP,aw, KODSM,DEGREE,rspi,gspi,common_files_path)
! The routine computes amplitudes, phases, frequencies and BODYW tide amplitude
! factors for a number of different Earth tide components using two
! different tidal potential developments.
! Version 930710, modified 000812 by E.Boyarsky

! Attention: This routine has finally not been tested for vertical
!            and horizontal displacements and for shear tidal strain !!!!

!  MODEL - Tidal potential development:
!           'C' - CARTWRIGHT-TAYLOR-EDDEN 1973, 505 WAVES
!           'T' - TAMURA 1987,                 1200 WAVES
!   DLAT - Ellipsoidal latitude, deg.)  |   in geodetic
!   DLON - Ellipsoidal longitude, deg.) |   reference
! HEIGHT - Ellipsoidal height, m        |   system GRS80
!   GRAV - GRAVITY IN m/s**2 (IF GRAV=0 IT IS REPLACED BY NORMAL GRAVITY)
!     AZ - AZIMUT, Deg. FROM NORTH DIRECTION (VALID ONLY FOR TIDAL TILT)
!     IC - Earth tide component to be computed:
!           -1  potential, m**2/s**2.
!            0  vertical acceleration, nm/s**2, (positive downward)
!            1  tilt in azimuth AZ, msec of arc
!            2  vertical displacement, mm
!            3  horizontal displacement in azim. AZ, mm
!            4  vertical strain, nstr
!            5  horizontal strain in azimuth AZ, nstr
!            6  areal tidal strain, nstr
!            7  shear tidal strain, nstr
!            8  volume tidal strain, nstr
!            9  ocean tides, mm
! CMOMINIT - Initial epoch, UTC
! JDINIT - Julian date for CMOMINIT
!    DTA - Reduction to ephemeris time TDT (Difference TDT-UTC), s
!   NWAV - Number of waves in the ordered tidal potential development
! PRWAVE = 'Y'  Tidal potential and tidal force development will be printed
!     LP - Output unit
!        Output:
!     IW - Number of defined tidal waves
!  AMPLW - Tidal amplitudes (mcGal, mseca...)
!  FAZEW - Tidal phases, radians at initial epoch
!  FREQW - Tidal frequencies, cycle/day
!  BODYW - BODYW tide amplitude factors
!         (then MAINWAVE sets: if RIGID='R' all BODYW=1.0, see also INLISTGRP).

! DAS(1...8), Deg.:
! DAS(1)  MEAN MOONTIME
! DAS(2)  Mean longitude of the Moon
! DAS(3)  Mean longitude of the Sun
! DAS(4)  Mean longitude of the perigee of the Moon's orbit
! DAS(5)  Negative mean longitude of the ascending node of it
! DAS(6)  Mean longitude of the perigee of the Sun's orbit
! DAS(7)  Period of Jupiter's opposition (Tamura 1987 development)
! DAS(8)  Period of Venus's conjunction  (Tamura 1987 development)
! DASP(1...8): Time derivatives of the corresponding variables DAS per hour

!   IUN4 - Formatted unit where the tidal potential development has to be
!          stored before the execution of ETPOTA (e.g. file etcpot)
!  IUN14 - Binary copy of file TAPE4.LST on file TAPE14.LST to save execution
!          time. ETPOTA opens the file with status 'OLD' if it exists,
!          Otherwise - with status 'NEW' and then TAPE4 will be copied on
!          TAPE14 during the execution of ETPOTA.
!     LP - OUTPUT UNIT

! Called routines:
!   - ETASTE computes astronomical elements
!   - ETGCOF computes geodetic coefficients
!        - ETLOVE computes latitude dependent elastic parameters
!   - OPEWAV opens file with wave list (Boyarsky)

   Implicit none
   LOGICAL(4) :: OUTALL, EXIS14
   character(len=:), allocatable :: FILFRM, FILBIN
   CHARACTER(5) :: CHERR
   CHARACTER(1) :: MODEL, PRWAVE
   CHARACTER(12) :: CMODEL
   CHARACTER(8) :: CUNIT
   CHARACTER(4) :: NAMEW
   INTEGER(2) :: K, NS(8), NP, J, JL, NRT, NRC
   INTEGER(4) :: IC, NWAV, IW, IUN4, LP, IUN14,  IERR, LMIN1=-1,aw
   CHARACTER(21) :: CMOMINIT
   character(*), intent(in) :: common_files_path
! MY      REAL*8    PSI, DT ???
   REAL(4) ::   HEIGHT
   REAL(8) ::   DLAT, DLON, GRAV, AZ, JDINIT,rspi,gspi,&
   &AMPLW(NWAV), FREQW(NWAV), FAZEW(NWAV), BODYW(NWAV),&
   &DT, DT20, X(3), HH(3), HH4, DAS(8), DASP(8),&
   &GK(12), PK(12), DELTA(12), DELTAR,&
   &DHD, DHT, DHTD, C1, C2, C3,AMDHT, DTA,amdhd
   INTEGER(1) ::    KODSM,DEGREE(NWAV)
   REAL(8) ::     OM0, OMR,&
   &GLAT(12), LLAT(12), HLAT(12), KLAT(12), TLAT(12),&
   &GRESON,   LRESON,   HRESON,   KRESON,   TRESON,&
   &DRAD=0.01745329251994330d0
   EXIS14=.TRUE.
   FILFRM=trim(common_files_path)//'WAVE-F.LST'
   FILBIN=trim(common_files_path)//'WAVE-B.LST'
   CHERR='ERROR'
! Compute geodetic coefficients and BODYW tide amplitude factors for the
! WAHR-DEHANT-ZSCHAU model. The NDFW resonance is approximated by
!     G0 - GRESON*(DOM - OM0)/(OMR - DOM),
! similar equations hold for the other components.

! Gravimetric amplitude factors, LOVE numbers h and k for zero to third degree
! tidal potential have been taken from DEHANT 1987, table 7, 8 and 9 for
! elliptical, uniformly rotating, oceanless Earth with liquid outer core and
! inelastic mantle (PREM Earth model with inelastic mantle from ZSCHAU) and for
! the fourth degree from DEHANT et al. 1989, table 6). The resonance factors
! GRESON have been computed to fit the difference between BODYW tide amplitude
! factors at waves O1 and PSI1 from DEHANT 1987, PREM model with elastic mantle
! (table 1 - 3). The NDFW resonance frequency is 15.073729 degree per
! hour = 1.004915267 CPD UT, taken from WAHR 1981 (because it is not given in
! any of DEHANT's papers).
! OM0    - Frequency of O1, deg./hour
! OMR    - Frequency of the FCN eigenfrequency, deg./hour
! GLAT   - Gravimetric factors at DLAT
! GRESON - Resonance factor for gravimetric factors
! HLAT   - LOVE-numbers h at DLAT
! HRESON - Resonance factor for the LOVE-number h(2,1)
! KLAT   - LOVE-numbers k at DLAT
! KRESON - Resonance factor for the LOVE-number k(2,1)
! LLAT   - SHIDA-numbers l at DLAT
! LRESON - Resonance factor for the SHIDA-number l(2,1)
! TLAT   - Tilt factors at DLAT
! TRESON - Resonance factor for tilt factor t(2,1)

!          Dimension 12 is for degrees and orders: | ETERNA33 has too:
!  (1)  2, 0         (4)  3, 0        (8)  4, 0    | (13) - (18) for degree 5
!  (2)  2, 1         (5)  3, 1        (9)  4, 1    | (19) - (25) for degree 6
!  (3)  2, 2         (6)  3, 2       (10)  4, 2    |
!                    (7)  3, 3       (11)  4, 3    |
!                                    (12)  4, 4    |

!     Geodetic coefficients:
   CALL ECOF30 (DLAT,DLON,HEIGHT,GRAV,AZ,IC,GK,PK,&
   &OM0,OMR,GLAT,HLAT,KLAT,LLAT,TLAT,&
   &GRESON,HRESON,KRESON,LRESON,TRESON,CUNIT,OUTALL,LP,rspi,gspi)

   DELTA  = 1.d0     ! All together
   DELTAR = 0.d0

   SELECT CASE (IC)
    CASE (-1)
      DELTA  = KLAT   ! All together
      DELTAR = KRESON
    CASE (0)
      DELTA  = GLAT   ! All together
      DELTAR = GRESON
    CASE (1)
      DELTA  = TLAT   ! All together
      DELTAR = KRESON - HRESON
   END SELECT

!	rewind aw
   open(aw,file='sumampl.txt')
!     Astronomical elements for initial epoch:
   CALL ETASTE (MODEL,DLON,CMOMINIT,DAS,DASP,JDINIT,DTA,OUTALL,LP)
!          ------

!     Interpolation factors for CTED 1973 potential coefficients at
!     start epoch by linear least squares interpolation (see WENZEL 1976)
   DT20 = (JDINIT-2451544.d0) / 36525.d0
   DT   = (JDINIT-2415020.d0) / 36525.d0
   X(1) = 0.550376d0 - 1.173312d0*DT
   X(2) = 0.306592d0 + 0.144564d0*DT
   X(3) = 0.143033d0 + 1.028749d0*DT

! OPENING FILE WITH WAVE LIST (BINARY OR FORMATTED)

   CALL OPEWAV (IW,FILFRM,FILBIN,EXIS14,PRWAVE,IUN4,IUN14,LP)
!          ------
   IF (MODEL.EQ.'C')  CMODEL = ' CTED 1973'
   IF (MODEL.EQ.'T')  CMODEL = ' TAMURA 1987'
   IF (MODEL.EQ.'U')  CMODEL = " User's File"
   IF (PRWAVE.EQ.'Y') WRITE (LP,56)  CMODEL,FILFRM,CMOMINIT,IC,IW,CUNIT
56 FORMAT (' TIDAL POTENTIAL FROM DEVELOPMENT -',A14,A49/&
   &' INITIAL EPOCH',A23/&
   &' COMPONENT',I6/ ' NUMBER OF WAVES',I6//&
   &'   NR.      ARGUM.Numbers  NP  H1870   H1924   H1960  ',&
   &'  H(T)    AMPL.   PHASE      FREQUENCY',40X,'FREQUENCY'/&
   &A63,9X,'[Deg]     [Deg./Hour]',38X,'[Cycle/Day]')

! TIDAL FORCE DEVELOPMENT FROM TIDAL POTENTIAL DEVELOPMENT
   IW   = 0

   DO  JL=1,1500
!     ~~~~~~~~~~~~~
!  NRC - CTED   1973 Wave Number
!  NRT - TAMURA 1987 Wave Number

      IF (EXIS14) THEN
         READ (IUN14,IOSTAT=IERR) NRT,NRC,K,NS,NP,HH,NAMEW,DHD,DHT,DHTD

         IF (IERR.EQ.-1) EXIT
         IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILBIN,LMIN1)
!                              --------
      ELSE
         READ(IUN4,"(5X,2I4,10I2,3F7.5,A5,F7.5,F8.6,F9.6)",IOSTAT=IERR)&
         &NRT,NRC,K,NS,NP,HH,NAMEW,DHD,DHT,DHTD


         IF (IERR.EQ.-1) EXIT
         IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILFRM,LMIN1)
! --------
! According to Melchior (p.46)
! argument = a*tau + b*s + c*h + d*p + e*N' + f*ps, where
! tau =NS(1) - average Lunar time
! s =NS(2) - average longitude of the Moon
! h =NS(3) - average longitude of the Sun
! p =NS(4) - longitude of the Moon's perigee
! N' =NS(5) - longitude of the ascending node of the Moon with the opposite sign
! ps =NS(6) - longitude of the Sun's perigee
!Tamura added two more terms: + g*u + h*v
! u =NS(7) - for Jupiter
! v =NS(8) - for Venus
!Below in the table:
! p - degree of potential
! a ... h - Arguments 1 - 8
! NP - phase number (need to add NP*PI/2 to the phase)
!COLUMN  28...29: ARGUMENT  7 (ONLY VALID FOR TAMURA 1987 POTENTIAL)
!COLUMN  30...31: ARGUMENT  8 (ONLY VALID FOR TAMURA 1987 POTENTIAL)
!COLUMN  32...33: PHASE NUMBER NP,  NP*PI/2 IS BE ADDED TO PHASE
!COLUMN  34     : BLANK
!COLUMN  35...40: CARTWRIGHT-TAYLER-EDDEN POTENTIAL AMPLITUDE FOR EPOCH 1870 HH(1)
!COLUMN  41     : BLANK
!COLUMN  42...47: CARTWRIGHT-TAYLER-EDDEN POTENTIAL AMPLITUDE FOR EPOCH 1924 HH(2)
!COLUMN  48     : BLANK
!COLUMN  49...54: CARTWRIGHT-TAYLER-EDDEN POTENTIAL AMPLITUDE FOR EPOCH 1960 HH(3)
!COLUMN  55     : BLANK
!COLUMN  56...59: DARWIN NAME OF THE WAVE
!COLUMN  60     : BLANK
!COLUMN  61...66: DOODSON POTENTIAL AMPLITUDE REFERRING TO EPOCH 1900        DHD
!COLUMN  67     : BLANK
!COLUMN  68...74: TAMURA  POTENTIAL AMPLITUDE REFERRING TO EPOCH 2000        DHT
!COLUMN  75     : BLANK
!COLUMN  76...83: TAMURA  TIME DERIVATIVE OF AMPLITUDE PER JULIAN CENTURY    DHTD
!COLUMN  84     : BLANK
!COLUMN  85...91: BUELLESFELD POTENTIAL AMPLITUDE
         WRITE (IUN14)            NRT,NRC,K,NS,NP,HH,NAMEW,DHD,DHT,DHTD

      END IF


      AMDHT=DHT
      amdhd=dhd

      IF (CUNIT.EQ.'mcGal') THEN
         HH(1) = HH(1) / 10.d0
         HH(2) = HH(2) / 10.d0
         HH(3) = HH(3) / 10.d0
         DHD   = DHD   / 10.d0
         DHT   = DHT   / 10.d0
         DHTD  = DHTD  / 10.d0
      END IF

      IF ((NRC.EQ.0.AND.MODEL.NE.'T')&
      &.OR.(NRT.EQ.0.AND.MODEL.EQ.'T'))  CYCLE
!              (This wave is absent in given model)
      IW = IW + 1

!       HH4 is JL-th wave amplitude that is interpolated for epoch DT
      HH4 = HH(1)*X(1) + HH(2)*X(2) + HH(3)*X(3)
!       IF (MODEL.EQ.'D')  HH4 = DHD
      IF (MODEL.EQ.'T')  HH4 = DHT + DHTD*DT20

      C2 = 0.d0
      C3 = 0.d0
      DO  J=1,8
         C2 = C2 + NS(J)*DAS(J)
         C3 = C3 + NS(J)*DASP(J)      ! Degree/Hour
      END DO
      J  = (K+1)*K/2 - 2 + NS(1)     ! for 1-st wave K=1, NS(1)=2  --->  J=1
      C2 = C2 + PK(J) + NP*90.d0
      BODYW(IW) = DELTA(J)
      IF (J.EQ.2)  BODYW(IW) = DELTA(J) + DELTAR*(C3-OM0)/(OMR-C3)

      C1 = HH4*GK(J)
      IF (C1.LT.0.d0) THEN
         C1 = -C1
         C2 =  C2 - 180.d0
      END IF
      C2 = dmod(C2,360.d0)
      DO WHILE (C2.LT.0.d0)
         C2 = C2 + 360.d0
      END DO
      DEGREE(IW)=K
!*	IF (NAMEW=='M2') THEN
!*	open(77, file='a.txt')
!*	write(77,*) IW, KODSM,DEGREE(IW)
!*	ENDIF
      IF (KODSM==2 .OR. KODSM==3 .OR. KODSM==4 .or. kodsm==5 .or.&
      &kodsm==6 .or. kodsm==7 .or. kodsm==8 .or. kodsm==9) THEN
         AMPLW(IW)=AMDHT

      ELSE
         AMPLW(IW) = C1
      ENDIF
      FREQW(IW) = C3/15.d0          ! Cycle/day
      FAZEW(IW) = C2*DRAD           ! Radian
!       FREQW(IW) = C3*DRAD           ! Radian/Hour
!                 if (iw.eq.900) write (lp,*) 'EPOT fazew M2',c2
      IF (PRWAVE.EQ.'Y')  WRITE&
      &(LP,"(1X,2I4,10I2,4(1X,F7.5),1X,F8.4,1X,F9.4,1X,F12.8,A5,&
      &           2(1X,F8.6),2(1X,F12.8))")&
      &NRT,NRC,K,NS,NP,HH,HH4,C1,C2,C3,NAMEW,&
      &DHD,DHT,DHTD,FREQW(IW)
      write(aw,'(a5,4x,f12.8)') namew, c1


   END DO
   write(aw,*) '***'

   IF (PRWAVE.EQ.'Y') THEN
      WRITE (LP,"(/' Number of waves',I6/)")  IW
      WRITE (*, "(/' Number of waves',I6/)")  IW
   END IF

   CLOSE (IUN4)
   CLOSE (IUN14)
!     -----
   RETURN
END

SUBROUTINE STOPREAD (DIAGN,FILNAM,NUMLIN)
!     ===================
! NUMLIN=0   '(first lines)'
! NUMLIN=-1  ' '
   Implicit none
   CHARACTER(5) ::   DIAGN
   CHARACTER*(*) FILNAM
   INTEGER(4) ::     NUMLIN,  L, L0=0
   CHARACTER(106) :: LINE

!*      CALL MUSVARAG ()
!          --------
   LINE = DIAGN//' at reading File '//FILNAM
!                5                  22   max. 22+48=70
   L = len_trim(LINE) + 1
   IF (NUMLIN.GT.0)  WRITE (LINE(L:),"('. Line',I9)")  NUMLIN
   IF (NUMLIN.EQ.0)  LINE(L:) = ' (first lines)'
   L = len_trim(LINE) + 12
   LINE(L:) = '.'
   LINE = trim(LINE)
!*      CALL STOP666 (L,LINE(1:L),L0)

!          -------
END

SUBROUTINE INLISP (FILNAM,IYC,NW,AMPLW,AMPLW1,FREQW,BODYW,FAZSM,&
NGR,NAMEGR,AMPFACTOR,FAZSHIFT,N1,N2,&
fazshift1,NWOCN,NAMEWAV,AMPOCN,FAZOCN,NUMROCN,&
CUNIT,MGRW,MOUT,LP,HSM,mp,ioss,mgr,AMPFACTOROC,FAZSHIFTOC,kodsm)
!*     4                   CUNIT,MGRW,MOUT,LP,HSM)
! NGR     - Number of wave groups
! AMPFACTOR - Delta-factors
! FAZSHIFT  - Phase shifts
! N1,N2     - Order numbers "From'-"To"
! NWOCN   - Number of waves to compute OCL effect
! NAMEWAV -   Names waves
! AMPOCN  -   Amplitudes
! FAZOCN  -   Phase shifts
! NUMROCN -   Order numbers
   IMPLICIT NONE
   integer(1) :: kodsm
   INTEGER(4) ::  NW, NGR, NWOCN, mp, mgr, MGRW, MOUT, LP,  JGR=1, IW, JL=1, IERR, LMIN1=-1, ioss
   INTEGER(2) :: IYC, N1(NGR), N2(NGR), NUMROCN(NWOCN), NTXT,&
   NLST, NT1=1, NT2=1200,IFH=18, IROW=5, ICOL=1, ISTRIPTAMU(4,3)
   REAL(8) :: AMPFACTOR(NGR), FAZSHIFT(NGR),AMPFACJ, FAZJ,FAZSHIFT1(NGR),&
   AMPOCN(NWOCN), FAZOCN(NWOCN),AMPFACTOROC(NGR),FAZSHIFTOC(NGR),DAM(1), BOD(1),&        ! Ngr
!                   DAM and BOD are need only for interface to MAINWAVE
!                   (ETERNA uses them as arrays)
   AMPLW1(NW),AMPLW(NW), FREQW(NW), BODYW(NW),FAZSM(NW),HSM(NW),&
   FREQSTA, FREQFIN, RADIAN=57.295779513082320d0
   real(8), allocatable, dimension(:) :: FREQ
   CHARACTER(1) :: RIGID
   CHARACTER(5) :: CHEOF
   CHARACTER(8) :: CUNIT
   CHARACTER(*) :: FILNAM
   CHARACTER(6)  NAMEGR(NGR), NAMEWAV(NWOCN)
   CHARACTER(60), allocatable, dimension(:) :: TXTGR                       ! Ngr
   CHARACTER(64), allocatable, dimension(:) :: LIST                       ! Ngr+NwOCN+3
   LOGICAL(4) :: FREQLI       ! Nw
   logical(4), allocatable, dimension(:) :: TAKEN
   CHARACTER(80) :: LINE, LINE1
   DATA          ISTRIPTAMU/1, 6,3,0,  8,17,10,12, 19,64,21,0/
! LIST(2) = 'NAME    from-to   from-to     FACTOR    SHIFT '
!            123456789 123456789 123456789 123456789 1234
!            .MM... 1038-1090  020-046     1.16000 -180.000
   RIGID='R'
   CHEOF='-EOF-'
   LINE=' '
   LINE1=' '
   FREQLI=.TRUE.
   NTXT = NGR  + NWOCN
   NLST = NTXT + 4
   ALLOCATE(TXTGR(NTXT), TAKEN(NW), FREQ(NGR), LIST(NLST), STAT=IERR)
!     """"""""
   ! IF (IERR.NE.0)  CALL STOPMEMO ()
!                          --------
   AMPFACTOR = 1.d0         ! alltogether
   FAZSHIFT  = 0.d0         ! alltogether
   fazshift1=0.d0
   TXTGR(1)  = 'TOTAL     1 1200    1 505    1.0000    0.0000'

!|NAME    NT1  NT2  NC1 NC2    DELTA      FAZE
!|Q1      282  424  129 193   1.0000     0.000
!|O1      425  482  194 219   1.0000     0.000
!|123456789 123456789 123456789 123456789 123456
!*      IF (NWOCN.GT.0) THEN
   REWIND (MGRW)
!       ------

   DO  WHILE (LINE(1:4).NE.'C***')
      READ (MGRW,"(A4)")  LINE


!*          IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
!                               --------
   END DO
   READ (MGRW,"(A)",IOSTAT=IERR)
!*      END IF

!                             BODY
!                          ~~~~~~~~~~



   DO JGR=1,NGR
      READ (MGRW,"(A60)",IOSTAT=IERR)  TXTGR(JGR)
      LINE1=TXTGR(JGR)
      READ(LINE1(36:42),'(F10.6)') HSM(JGR)

!                          write (*,*) jgr,'|',txtgr(jgr)
      IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
!                             --------
   END DO

   NT1 = -1
   WRITE (MOUT,"(I5)") NGR
   WRITE (MOUT,"(A60)") (TXTGR(JGR),JGR=1,NGR)
   WRITE (LP,  "(A60)") (TXTGR(JGR),JGR=1,NGR)

   WRITE (LP,  *) ' '
   WRITE (MOUT,*) ' '
!             write (*,"(a60)")  (txtgr(jgr),jgr=1,ngr)

!*      call settextposition (IROW,ICOL,CURPOS)
   LIST(1) = 'GROUP    TAMURA    AMPLIT.   PHASE'
   LIST(2) = 'NAME    from-to    FACTOR    SHIFT'
!                123456789 123456789 123456789 12345
!                .MM... 1038-1090  1.16000 -180.000

   IYC = 100
!*      CALL CLEADOWN (IYC)
!          --------
   ICOL = 1
   IROW = 7
   ! call settextposition (IROW,ICOL,CURPOS)

   IF (NGR.EQ.0) THEN
      NGR = 1
      NAMEGR(1)    = 'TOTAL'
      AMPFACTOR(1) = 1.16
      FAZSHIFT(1)  = 0.0
   END IF

   if (kodsm==0) then
      DO  JGR=1,NGR
         LINE=TXTGR(JGR)
         CALL FREQNUMBR (FILNAM,JL,TXTGR(JGR),NW,FREQW,JGR,&
!            ---------  -------------------------------->
         &AMPFACJ,FAZJ,NAMEGR(JGR),&
!                       <-----------------------
         &FREQSTA,FREQFIN,N1(JGR),N2(JGR),LP)
!                       <------------------------------ ->
         NT1 = N1(JGR)
         NT2 = N2(JGR)
!                                       write (*,*) jgr,n1(jgr),n2(jgr)
         AMPFACTOR(JGR) = AMPFACJ
         FAZSHIFT(JGR)  = FAZJ
         FAZSM(JGR)=FREQSTA
         AMPFACTOROC(JGR) = AMPFACJ
         FAZSHIFTOC(JGR)  = FAZJ

! SEARCH for RIGID Earth tide amplitude DAM, frequency FREQ
!        of the main wave in the group
! CHECK of an OVERLAP
         TAKEN = .FALSE.      ! All together
         CALL MAINWAVE (NW,AMPLW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,CUNIT,&
!            --------  ------------------------------------->
         &JGR,NAMEGR(JGR),AMPFACTOR(JGR),FAZSHIFT(JGR),&
!                      ------------------------------------------->
         &FREQLI,FREQSTA,FREQFIN,N1(JGR),N2(JGR),&
!                      ------------------------------------->
         &DAM(1),FREQ(JGR),BOD(1),LINE,LP,mp, IOSS,kodsm,mgr)
!*     3                 DAM(1),FREQ(JGR),BOD(1),LINE,LP)

!                      <---------------------- ------>
         WRITE (LIST(JGR+2),"(A7,I5,'-',I4,F9.5,F10.4)")&
         &NAMEGR(JGR),NT1,NT2,AMPFACTOROC(JGR),FAZSHIFTOC(JGR)
         LIST(JGR+2)(14:17) = adjustl(LIST(JGR+2)(14:17))
         IF (NT1.EQ.-1)  LIST (JGR+2)(8:17)  = ' '     ! blank field TAMU
         FAZSHIFTOC(JGR)  = FAZSHIFTOC(JGR) / RADIAN
      END DO
      ! CALL WRGSTRIP (NGR+2,LIST,L64,IYC,IFH,ISTRIPTAMU,L100)
!          --------
   else
      DO  JGR=1,NGR
         LINE=TXTGR(JGR)
         CALL FREQNUMBR (FILNAM,JL,TXTGR(JGR),NW,FREQW,JGR,&
!            ---------  -------------------------------->
         &AMPFACJ,FAZJ,NAMEGR(JGR),&
!                       <-----------------------
         &FREQSTA,FREQFIN,N1(JGR),N2(JGR),LP)
!                       <------------------------------ ->
         NT1 = N1(JGR)
         NT2 = N2(JGR)
!                                       write (*,*) jgr,n1(jgr),n2(jgr)
         AMPFACTOR(JGR) = AMPFACJ
         FAZSHIFT(JGR)  = FAZJ
         FAZSM(JGR)=FREQSTA
         FAZSHIFT1(JGR)  = FAZJ

! SEARCH for RIGID Earth tide amplitude DAM, frequency FREQ
!        of the main wave in the group
! CHECK of an OVERLAP
         TAKEN = .FALSE.      ! All together

         CALL MAINWAVE (NW,AMPLW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,CUNIT,&
!            --------  ------------------------------------->
         &JGR,NAMEGR(JGR),AMPFACTOR(JGR),FAZSHIFT(JGR),&
!                      ------------------------------------------->
         &FREQLI,FREQSTA,FREQFIN,N1(JGR),N2(JGR),&
!                      ------------------------------------->
         &DAM(1),FREQ(JGR),BOD(1),LINE,LP,mp, IOSS,kodsm,mgr)
!                      <---------------------- ------>
         WRITE (LIST(JGR+2),"(A7,I5,'-',I4,F9.5,F10.4)")&
         &NAMEGR(JGR),NT1,NT2,AMPFACTOR(JGR),FAZSHIFT(JGR)
         LIST(JGR+2)(14:17) = adjustl(LIST(JGR+2)(14:17))
         IF (NT1.EQ.-1)  LIST (JGR+2)(8:17)  = ' '     ! blank field TAMU
         FAZSHIFT(JGR)  = FAZSHIFT(JGR) / RADIAN
      END DO
      ! CALL WRGSTRIP (NGR+2,LIST,L64,IYC,IFH,ISTRIPTAMU,L100)
!          --------
   endif
!                             OCEAN
!                          ~~~~~~~~~~~
   IF (NWOCN.GT.0) THEN
      LINE = ' '
      DO
         READ  (MGRW,"(A70)",IOSTAT=IERR)  LINE
         IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
!                               --------
         IF (LINE(1:4).EQ.'C***')  EXIT
         WRITE (MOUT,"(A70)",IOSTAT=IERR)  LINE
      END DO
      READ (MGRW,"(A)",IOSTAT=IERR)
      WRITE (MOUT,"(I5)")  NWOCN

      LIST(NGR+3) = ' '
      LIST(NGR+4) = ' OCEAN'
      IYC = IYC + IFH*(NGR+2)

      DO  IW=1,NWOCN
         READ  (MGRW,"(A11,2F10.6)")  LINE,AMPOCN(IW),FAZOCN(IW)

         WRITE (MOUT,"(A11,2F12.6)")  LINE,AMPOCN(IW),FAZOCN(IW)
         LINE = adjustl(LINE)
         NAMEWAV(IW) = LINE(1:4)

!                write (lp,*) jgr,'|',namegr(jgr),'|',ampfacj,fazj
         CALL NAMENUMR (NAMEWAV(IW),NUMROCN(IW),LP)
!              --------
!                write(lp,*) jgr,' |',namegr(jgr),'| nt1-nt2',nt1,nt2
         WRITE (LIST(IW+NGR+4),"(A7,I7,3X,F9.5,F10.4)")&
         &NAMEWAV(IW),NUMROCN(IW),AMPOCN(IW),FAZOCN(IW)
         FAZOCN(IW)  = FAZOCN(IW) / RADIAN
         ! CALL WRGSTRIP (IW+2,LIST(NGR+3),L64,IYC,IFH,ISTRIPTAMU,L100)
!              --------
      END DO
   END IF

!*      IDUMMY4 = messageboxqq ('Tidal parameters OK?'C, ' 'C,
!*     1          MB$OKCANCEL.OR.MB$DEFBUTTON1)
!*      IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
!                                       --------
   DEALLOCATE (LIST, FREQ, TAKEN, TXTGR, STAT=IERR)
!     """"""""""
!      CLOSE (MGRW)
!     -----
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

SUBROUTINE CAPLET (N,LINE)
!               Changes small letters with capital ones
   Implicit none
   INTEGER(4) ::   N
   INTEGER(2) ::   L, K
   CHARACTER(LEN=N) :: LINE
   CHARACTER(1) :: CH

   DO  L=1,N
      CH = LINE(L:L)
      K  = ichar(CH)
      SELECT CASE (K)
       CASE (97:122, 160:175)
         K = K - 32
       CASE (224:239)
         K = K - 80
      END SELECT
      CH = char(K)
      LINE(L:L) = CH
   END DO
   RETURN
END

SUBROUTINE ADDPOINT (N,LINE)
! Adds "point" at the tail of LINE, if "point" is missing in LINE
   Implicit none
   INTEGER(4), INTENT(IN) ::  N
   INTEGER(4) ::  M
   CHARACTER (LEN=N), INTENT(INOUT) :: LINE

   IF (INDEX(LINE,'.').LE.0) THEN
      M = LEN_TRIM(LINE) + 1
      IF (M > N)  STOP 'Trap in ADDPOINT: M>N'
      LINE(M:M) = '.'
   END IF
   RETURN
END

SUBROUTINE INTERFIX (PARM)
! Standartization of Time interval that must be in form 'DDDD_HH_MM_SS'
! to read with BN, and PARM is after = adjustl(PARM)
! but is written in free form (f.e. 'DD H:MM:SS'),
! Separators can be as ' ' or ':'.
   Implicit none
   CHARACTER(16) :: PARM, WORK
   INTEGER(2) ::    J, K, M1(4), M2(4)
   DATA         M1/1, 6, 9, 12/, M2/4, 7, 10, 13/
   WORK = ' '
   DO  K=1,16
      IF (PARM(K:K).EQ.':')  PARM(K:K) = ' '
   END DO
   DO  J=1,4
      PARM = adjustl(PARM)
      DO  K=2,16
         IF (PARM(K:K).EQ.' ') THEN
            WORK(M1(J):M2(J)) = PARM(1:K)
            PARM(1:K) = ' '
            EXIT
         END IF
      END DO
   END DO
   PARM = WORK
   RETURN
END

SUBROUTINE ABCHECK (PARSET,PARNAME,NALLOW,ALLOW,LINE,ERROR)
   Implicit none
   INTEGER(4) ::    NALLOW, J
   CHARACTER(1) ::  PARSET
   CHARACTER(LEN=NALLOW) :: ALLOW
   CHARACTER(16) :: PARNAME
   CHARACTER(70) :: LINE
   LOGICAL(4) ::    ERROR

   ERROR = .TRUE.
   DO  J=1,NALLOW
      IF (PARSET.EQ.ALLOW(J:J))  ERROR =.FALSE.
   END DO

   IF (ERROR) THEN
      WRITE (LINE,"('Invalid',A17,'  Valid:',A2,5(',',A2,:))")&
      &PARNAME, (ALLOW(J:J),J=1,NALLOW)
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

SUBROUTINE INS0 (N,LINE)
! Convertion  ' -.' ---> '-0.'  and   ' .' ---> '0.'
   Implicit none
   INTEGER(4) ::  N
   INTEGER(2) ::  J
   CHARACTER (LEN=N) :: LINE
   IF (N.GT.1) THEN
      IF (LINE(1:2).EQ.' .')  LINE(1:1) = '0'
   END IF
   IF (N.GE.3) THEN
      DO  J=3,N
         IF (LINE(J:J).EQ.'.') THEN
            IF (LINE(J-2:J-1).EQ.' ')  LINE(J-1:J-1) = '0'
            IF (J.GT.3) THEN
               IF (LINE(J-3:J-1).EQ.'  -')  LINE(J-2:J-1) ='-0'
            END IF
         END IF
      END DO
   END IF
   RETURN
END

SUBROUTINE SMALET (N,LINE)
!               Changes capital letters with small ones
   Implicit none
   INTEGER(4) ::   N
   INTEGER(2) ::   L, K
   CHARACTER (LEN=N) :: LINE
   CHARACTER(1) :: CH

   DO  L=1,N
      CH = LINE(L:L)
      K  = ichar(CH)
      SELECT CASE (K)
       CASE (65:90, 128:143)
         K = K + 32
       CASE (144:159)
         K = K + 80
      END SELECT
      CH = char(K)
      LINE(L:L) = CH
   END DO

   RETURN
END

SUBROUTINE WRDATTIM (PRGNAM,LP)
! If LP<0  "blanks" instead of "tildas"
! Writes PRGNAM and current date and time to file LP
   Implicit none
   INTEGER(4) ::    LP,  LPR, L
   CHARACTER(*) :: PRGNAM
   CHARACTER(20) :: LINE
   CHARACTER(40) :: FMTOUT
!                          123456789 123456789 123456789 1234567890
   FMTOUT="(/Ann,1X,mm('~'),1X,2(A4,1X),A2,':',A2/)"
   LPR = iabs(LP)
   FMTOUT(14:14) = '~'
   IF (LP.GT.0)  FMTOUT(14:14) = ' '
   L = len_trim(PRGNAM)
   L = max0(L,1)
   WRITE (FMTOUT(4:5),  "(I2)")  L
   WRITE (FMTOUT(10:11),"(I2)")  60-L
   call date_and_time (LINE(1:8),LINE(11:20))
   WRITE (LPR,FMTOUT)  PRGNAM,&
   &LINE(1:4),LINE(5:8),LINE(11:12),LINE(13:14)
   RETURN
END

SUBROUTINE OPENFL (FILNAM,RDWR,FULLPATH,LENPATH,IUNIT)
!     =================
! Opening file directly without Browser
!     USE MSFLIB
   Implicit none
   CHARACTER*(*) FILNAM
   CHARACTER(5) ::   RDWR,  WRIAPP
   CHARACTER(260) :: FULLPATH
   INTEGER(4) ::     LENPATH, IUNIT,  LENBLK=65536,&
   &DEFBUTT, IDUMMY4, L, L0=0, L2=2, L260=260
   LOGICAL(4) ::     OPENED, EXIS

   WRIAPP='WRIAP'

   L = len_trim(FILNAM)
   OPENED   = .FALSE.
   FULLPATH = FULLPATH(1:LENPATH)//FILNAM
   INQUIRE (FILE=FULLPATH,EXIST=EXIS)
!     -------
!                              write (*,*) 'OPENFL: filnam=',filnam
! 						     write (*,*) ' rdwr=',rdwr,'  exis=',exis
! 						     write (*,*) ' fullpath//fname=',fullpath
!                              write (*,*) ' '
!                              pause ' '
!     DEFBUTT = MB$DEFBUTTON1
   IF (RDWR.EQ.WRIAPP) THEN
      RDWR    = 'WRITE'
!       DEFBUTT = MB$DEFBUTTON2
   END IF

   IF (EXIS.AND.RDWR.EQ.'WRITE') THEN
!       IDUMMY4 = messageboxqq
!    1          ('Overwrite  '//FILNAM(1:L)//'     ("No" = Append)'C,
!    2           'File Exists'C,
!    3            MB$YESNOCANCEL.OR.DEFBUTT.OR.MB$ICONQUESTION)
!       IF (IDUMMY4.EQ.MB$IDCANCEL)  call exit (L2)
!       IF (IDUMMY4.EQ.MB$IDNO) THEN
!         OPEN (IUNIT,FILE=FULLPATH,ACTION='WRITE',BLOCKSIZE=LENBLK,
!*         ----
!    1          ACCESS='APPEND')
!         OPENED = .TRUE.
!       END IF
   END IF
   IF (.NOT.EXIS.AND.RDWR.EQ.'READ ') THEN
!       IDUMMY4 = messageboxqq
!    1      ('File  '//FULLPATH(1:LENPATH)//FILNAM(1:L)//' 'C,
!    2       'File does not Exists'C, MB$OK.OR.MB$ICONSTOP)
      PRINT *, 'Error code:', L0
      stop
   END IF
   IF (.NOT.OPENED) THEN
      IF (RDWR.EQ.'RW') THEN
         OPEN (IUNIT,FILE=FULLPATH,ACTION='READWRITE')
!         ----
      ELSE
!                        write (*,*) 'OPENFL-fullpath=',fullpath
!                        write (*,*) 'iunit=',iunit
!                        write (*,*) 'action=',rdwr
!                        write (*,*) 'blocksize=',lenblk
!                        write (*,*) 'file=',fullpath
         OPEN (IUNIT,FILE=FULLPATH,ACTION=RDWR)
!         ----
      END IF
   END IF
   CALL CAPLET (L260,FULLPATH)
!          ------
   RETURN
END

SUBROUTINE READGRWOPIS (FILNAM,MAXGR,NGR,LINE,MGRW,MOUT)
! READING COMMENTS FROM GRW-FILE AND NUMBER OF WAVES (WAVE GROUPS)
   Implicit none
   INTEGER(4) ::   MAXGR, NGR, MGRW, MOUT,&
   &JL=0, LOUT, IERR, L1=1, LMIN1=-1, L47=47
   CHARACTER(48) :: FILNAM
   CHARACTER(*) :: LINE
   CHARACTER(5) :: CHERR, CHEOF

   CHERR='ERROR'
   CHEOF='-EOF-'

   LOUT = iabs(MOUT)
   LINE = ' '
   IF (MOUT.GT.0)  WRITE (MOUT,*) ' '
   DO
      JL = JL + 1
      READ (MGRW,"(A70)",IOSTAT=IERR)  LINE

!*        IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
!                             --------
      IF (LINE(1:4).EQ.'C***')  EXIT
      IF (MOUT.GT.0)  WRITE (LOUT,"(A70)")  LINE
      CALL CAPLET (L1,LINE)
!            ------
   END DO

   JL = JL + 1
   READ (MGRW,"(A5)",IOSTAT=IERR)  LINE
!*      IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,JL)
!                           --------
!                           write (6,*) 'jl',jl,'|',line
   READ (LINE,"(I5)",IOSTAT=IERR)  NGR
!*      IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILNAM,JL)
!                          --------
!*      IF (NGR.GT.MAXGR) THEN
!*        WRITE (LINE,"('Number of wave groups exceeds',I6)")  MAXGR
!*        CALL STOP666 (L47,LINE,LOUT)
!            -------
!*      END IF
   RETURN
END

SUBROUTINE STOP666 (L,TEXT,LP)
   Implicit none
   INTEGER(4) ::        L, LP,  L666=666
   CHARACTER(LEN=L) :: TEXT

!     TEXT(L-11:) = ' '
   IF (LP.GT.0) THEN
      WRITE (LP,*)  TEXT
      WRITE (LP,*) ' '
   END IF

   TEXT(L-11:L) = '.  Exit code'
   ! call setmessageqq (TEXT(1:L)//'________',QWIN$MSG_TERM)
   print *, 'Error code:', L666
   stop
   ! call exit ()
END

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
   INTEGER(4) ::    L0=0, L45=45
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

SUBROUTINE FREQNUMBR (FILGRP,JL,LINE,NW,FREQW,J,&
&CORD,CORF,NAMEGR,FREQSTA,FREQFIN,NSTA,NFIN,LP)
!                           <------------------------ ->
! Input of Group Frequencies "From - To", CORD, CORF, NAMEGR  (by reading LINE)
! and convertion of Frequencies to Wave Numbers

! MGRP - File .GRP

!|123456789 123456789 123456789 123456789 123456789 1234567890
!|TIDALPARAM=  0.000000  0.600000   1.00000    0.0000 long
!|TIDALPARAM=  0.600001  0.910000   1.07986   -21.834 Q1
!| ...
!|TIDALPARAM=  3.500001  7.000000  40.27826   -176.84 M4M6
!      USE MSFLIB
   Implicit none
   CHARACTER*(*) FILGRP
   CHARACTER(60) :: LINE
   INTEGER(4) :: NW, LP, J, JL,  IERR, L0=0, L40=40, L72=72
   INTEGER(2) :: NSTA, NFIN,  IW
   REAL(8) ::    FREQW(NW), CORD, CORF, FREQSTA, FREQFIN  ! ,
!    1              PI12/0.261799387799149436538d0/      ! 2Pi/24=Pi/12
   CHARACTER(6) :: NAMEGR
   CHARACTER(10) :: DIAGN
   CHARACTER(5) :: CHERR, CHEOF
   LOGICAL(4) :: FOUND

   DIAGN='ERROR in'
   CHERR='ERROR'
   CHEOF='-EOF-'

   READ (LINE,"(11X,4F10.6,1X,A6)",IOSTAT=IERR)&
   &FREQSTA,FREQFIN,CORD,CORF,NAMEGR


!*      IF (IERR.LT.0)  CALL STOPREAD (CHEOF,FILGRP,J+JL)
!*      IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILGRP,J+JL)
!                          --------

   IF (FREQFIN.LT.FREQSTA) THEN
      LINE(1:10)  = DIAGN
      LINE(42:60) = '   Freq-2 < Freq-1'
!*        CALL STOP666 (L72,LINE,L0)
!            -------
   END IF
!                    write (lp,*)  line

!                    write (lp,*) 'freqsta-nfin',freqsta,freqfin
!     FREQSTA = FREQSTA * PI12        ! ----> radian/hour
!     FREQFIN = FREQFIN * PI12
!                    write (lp,*) '          ',freqsta,freqfin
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
!*        CALL STOP666 (L40,LINE,LP)
!            -------
   END IF

!                    write (lp,*) 'freqfin',freqfin
   FOUND = .FALSE.
   DO  IW=NSTA,NW
!                    write (lp,*) 'freqw(iw)',iw,freqw(iw)
      IF (FREQFIN.LT.FREQW(IW)) THEN
         FOUND = .TRUE.
         NFIN  = IW - 1
         EXIT
      END IF
   END DO
   IF (.NOT.FOUND)  NFIN = NW
!       LINE = 'Invalid frequency '//LINE(22:31)
!       CALL STOP666 (L40,LINE,LP)
!           -------
!     END IF
!                if (iw.le.nw) write (lp,*) 'freqw(iw)',iw,freqw(iw)
!                              write (lp,*) 'nsta nfin',nsta,nfin
!                              if (.not.found)  pause 'debug'
   RETURN
END

SUBROUTINE MAINWAVE (NW,AMPLW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,&
&CUNIT,JGR,NAMEGR,AMPLFAC,FAZSHIFT,FREQGRP,&
&FREQSTA,FREQFIN,NSTA,NFIN,&
&DAM,FREQ,BOD,LINE,LP,mp, IOSS,kodsm,mgr)
! 1.Search the MAIN WAVE in the given group and get its
!     amplitude DAM, frequency FREQ and amplitude factor BODYW.
! 2. Check of an OVERLAP amongst wave groups.
! 3. Output of table with parameters of MAIN WAVE in each group.

! FREQW - in Degrees/Hour
! FREQ  - in Cycles /Day

   Implicit none
   INTEGER(4) :: NW, JGR, mp,mgr, LP,  L74=74, L78=78, ioss
   INTEGER(2) :: NSTA, NFIN, IW
   REAL(8) ::    AMPLFAC, FAZSHIFT, DAM,dam1, FREQ, BOD,fzz,azz,hsq
   REAL(8) :: AMPLW1(NW),AMPLW(NW),FREQW(NW), BODYW(NW), FREQSTA, FREQFIN
   LOGICAL(4) :: FREQGRP, TAKEN(NW)
   CHARACTER(1) ::  RIGID
   CHARACTER(6) ::  NAMEGR,woo
   character(70) :: linew
   CHARACTER(8) ::  CUNIT
   character(12) :: foz,aoz
   CHARACTER(24) :: EDITGRP
   CHARACTER(64) :: LINE    ! Work string
   character(2) ::  ocnout
   integer(1) ::    kodsm

   EDITGRP='.  Edit file .GRP please'

   if (kodsm==2 .or. kodsm==3 .or. kodsm==4) cunit='mm'
   if (kodsm==5 .or. kodsm==6) cunit='nrad'
   IF (kodsm==7 .or. kodsm==8 .or. kodsm==9) cunit='nstr'
   IF (NFIN.LT.NSTA.OR.NFIN.GT.NW) THEN
      WRITE (LP,"(' Group',I5,'. Wave numbers:',I5,' -',I4)") JGR,NSTA,NFIN
      LINE = 'Invalid Wave Number(s) In Group '//NAMEGR//EDITGRP
!*        CALL STOP666 (L74,LINE,LP)
!            -------
   END IF
!**	open (77777, file='a.txt')
   DAM   = -1.d20
   DAM1   = -1.d20
   DO  IW=NSTA,NFIN
!              write (LP,"(3i6,2f15.6)") iw,nsta,nfin,amplw(iw),bodyw(iw)
! Check of overlap:
      IF (.NOT.TAKEN(IW)) THEN
         TAKEN(IW) = .TRUE.
      ELSE
         WRITE (LINE,"('Wave',I5,&
         &                 ' listed TWICE (and others may be)')")  IW
!*          CALL STOP666 (L78,LINE,LP)
!              -------
      END IF
! Search of maximum AMPLW
!       BODYW(IW) = AMPLFAC
!**      write (77777, *) nsta,' ',nfin,' ',amplw1(iw),' ',namegr
      IF (RIGID.EQ.'R')  BODYW(IW) = 1.d0
      IF (AMPLW1(IW).GT.DAM) THEN
         DAM  = AMPLW1(IW)
         FREQ = FREQW(IW)
         BOD  = BODYW(IW)
      END IF
   END DO
   dam1=dam
   if (kodsm==2 .or. kodsm==3 .or. kodsm==4 .or.kodsm==5 .or.&
   &kodsm==6)  then
      IF (JGR.EQ.1) THEN
         write (lp,'(" ")')
         WRITE (LP,"(23X,'MAIN WAVE theoretic parameters '/&
         &    9X,'Delta-factors and phase lags for the Earth with ocean'/)")
         IF (FREQGRP) THEN

            WRITE (LP,113)  CUNIT
!| N Wave   <------- From...To ------->     AMPL.    FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
!| N Wave       From-To       From-To       AMPL     FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
113         FORMAT ('   N Wave   <------- From...To ------->       AMPL.',&
            &'          FREQUENCY        '/&
            &'     Group     Cycle/Day        Numbers   ',A12,&
            &'       Cycle/Day         '  )
         ELSE
            WRITE (LP,114)  CUNIT
114         FORMAT (69X,'Wahr-Dehant'/&
            &'   N Wave   From - To        ',&
            &'Amplitude  Fase Del.    DELTA'/&
            &6X,'Group',A23,'  Cycle/Day    ')
         END IF
      END IF
!|   N Wave              From-To             AMPL.    FREQUENCY  Freq_Transf_Function
!|     Group       Cycle/Day       Numbers  nm/s**2    Cycle/Day     Delta     Deg.
!|   1. Q1     0.501370 0.911390 282- 424   56.009266   0.893244   1.000000   0.000000   1.152572

      WRITE (LINE,"(I4)") NFIN
      LINE = adjustl(LINE)
!	WRITE(*,*) OCNOUT
!	PAUSE' '

   else
      IF (JGR.EQ.1) THEN
         write (lp,'(" ")')
         WRITE (LP,"(23X,'MAIN WAVE theoretic parameters '/&
         & 9X,'Delta-factors and phase lags for the Earth with ocean'/)")
         IF (FREQGRP) THEN

            WRITE (LP,115)  CUNIT
!| N Wave   <------- From...To ------->     AMPL.    FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
!| N Wave       From-To       From-To       AMPL     FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
115         FORMAT ('   N Wave   <------- From...To ------->       AMPL.',&
            &'          FREQUENCY        Amplitude        Phase Lag.'/&
            &'     Group     Cycle/Day        Numbers   ',A12,&
            &'       Cycle/Day         Factor          Deg.'  )
         ELSE
            WRITE (LP,116)  CUNIT
116         FORMAT (69X,'Wahr-Dehant'/&
            &'   N Wave   From - To       AMPL.    FREQUENCY  ',&
            &'Amplitude  Fase Del.    DELTA'/&
            &6X,'Group',A23,'  Cycle/Day    Factor     Deg.')
         END IF
      END IF
!|   N Wave              From-To             AMPL.    FREQUENCY  Freq_Transf_Function
!|     Group       Cycle/Day       Numbers  nm/s**2    Cycle/Day     Delta     Deg.
!|   1. Q1     0.501370 0.911390 282- 424   56.009266   0.893244   1.000000   0.000000   1.152572

      WRITE (LINE,"(I4)") NFIN
      LINE = adjustl(LINE)
!	WRITE(*,*) OCNOUT
!	PAUSE' '
   endif
   rewind mp
!	do while(.not.eof(mp))
   do while(is_iostat_end(mp))
      read(mp, '(a70)') linew
      woo=adjustl(linew(2:6))
      aoz=adjustl(linew(11:21))
      foz=adjustl(linew(25:37))
      read(aoz,'(f10.5)') azz
      read(foz,'(f10.5)') fzz
      if (woo.eq.namegr) then
         amplfac=azz
         fazshift=fzz
      endif
   enddo
   if (kodsm==7 .or. kodsm==8 .or. kodsm==9 ) then
      rewind mgr
!      do while(.not.eof(mgr))
      do while(.not. is_iostat_end(mgr))
         read(mgr, '(a70)') linew
         woo=adjustl(linew(2:6))
         aoz=adjustl(linew(11:21))
         read(aoz,'(f10.5)') azz
         if (woo.eq.namegr) then
            amplfac=azz
         endif
      enddo
   endif
   if (kodsm==2 .or. kodsm==3 .or. kodsm==4 .or.kodsm==5 .or.&
   &kodsm==6 .or. kodsm==7 .or. kodsm==8 .or. kodsm==9 ) then
      IF (KODSM==7 .or. kodsm==8 .or. kodsm==9) THEN
         dam= dam1*amplfac
         fazshift=0.d0
         freq=0.d0
      endif
      IF (FREQGRP) THEN
         WRITE (LP,"(I4,A7,2(F9.6),I5,'-',A4,1X,4(1X,F15.10))")  JGR,&
         &NAMEGR,FREQSTA,FREQFIN,NSTA,LINE,DAM,FREQ

      ELSE
         WRITE (LP,"(I4,A7,1X,I4,'-',A4,1X,4(1X,F15.10))")&
         &JGR,NAMEGR,NSTA,LINE,DAM,FREQ

      END IF
   else
      IF (FREQGRP) THEN
         WRITE (LP,"(I4,A7,2(F9.6),I5,'-',A4,1X,4(1X,F15.10))")  JGR,&
         &NAMEGR,FREQSTA,FREQFIN,NSTA,LINE,DAM,FREQ,AMPLFAC,FAZSHIFT

      ELSE
         WRITE (LP,"(I4,A7,1X,I4,'-',A4,1X,4(1X,F15.10))")&
         &JGR,NAMEGR,NSTA,LINE,DAM,FREQ,AMPLFAC,FAZSHIFT
      endif
   endif
   RETURN
END

SUBROUTINE NAMENUMR (NAME,NUMR,LP)
!     ===================  ---> <--- ->
!     INPUT:
! NAME - Wave name
!     OUTPUT:
!  NUM - Tamura's number of a wave

   CHARACTER(4) :: NAME,  NAM(34)
   INTEGER(2) :: NUMR
   INTEGER(4) :: LP,  NUM(34), J, N=34, L4=4, L34=34
   LOGICAL(4) :: FOUND
   DATA  NAM/'M2',      'M0S0',    'K1',       'S2',     'O1',&
   &'P1',      'N2',      'MF',       'K2',     'MM',&
   &'SSA',     'Q1',      'NI2',      'MTM',    'M1',&
   &'J1',      'MI2',     'L2',       'T2',     '2N2',&
   &'OO1',     'MSM',     'RO1',      'MSF',    'M3',&
   &'SA',      'SIG1',    'PI1',      '2Q1',    'FI1',&
   &'EPS2',    'LMB2',    'S1',       'R2'/,&
   &NUM/900,           1,      560,        987,      446,&
   &540,         850,      131,       1003,       62,&
   &26,         391,      866,        186,      508,&
   &609,         815,      952,        982,      801,&
   &654,          46,      409,        106,     1151,&
   &14,         359,      535,        344,      579,&
   &775,         943,      550,        993/

   CALL CAPLET (L4,NAME)
!          ------
!                     write (*,*) ' |',name,'|'
   FOUND = .FALSE.
   DO  J=1,N
      IF (NAME.EQ.NAM(J)) THEN
         FOUND = .TRUE.
         EXIT
      END IF
   END DO
!*      IF (.NOT.FOUND)  CALL STOP666 (L34,'Invalid Wave name '//NAME,LP)
!                           -------
   NUMR  = NUM(J)
   RETURN
END

SUBROUTINE ECOF30 (DLAT,DLON,HEIGHT,GRAV,AZ,IC,GK,PK,&
OM0,OMR,G,H,K,L,T,GRESON,HRESON,KRESON,LRESON,TRESON,&
CUNIT,OUTALL,LP,RSPI,GSPI)
! Computes the geodetic coefficients for the tidal potential developments,
! DOODSON's normalization.
! Version 930706, modified 000812 by E.Boyarsky
! DLAT   - Latitude, deg.  |  Ellipsoidal values
! DLON   - Longitude, deg. |  in geodetic  reference
! HEIGHT - Height, m       |  system GRS80
! GRAV - Gravity (m/s**2). If GRAV < 9.50, it will be replaced by normal
!         gravity in the system above.
!   AZ - Azimuth, deg. (for tidal tilt only)
!   IC - Earth tide component to be computed (GC are geodetic coefficients):
!          -1  potential, GC in m**2/s**2
!           0  vertical acceleration, GC in nm/s**2,(positive down)
!           1  horizontal acceleration (tidal tilt) in azimuth AZ,GC in mas
!           2  vertical displacement, GC in mm
!           3  horizontal displacement in azim. AZ, GC in mm
!           4  vertical strain, GC in nstr
!           5  horizontal strain in azimuth AZ, geod. coeff., nstr
!           6  areal tidal strain, GC in nstr
!           7  shear tidal strain, GC in nstr
!           8  volume tidal strain, GC in nstr
!           9  ocean tides, GC in mm
! LP  - Formatted line printer unit
!     Output:
! GK - Geodetic coefficients  |   for degrees
! PK - Phases (deg.)          |   and orders:
!  (1)  2, 0         (4)  3, 0        (8)  4, 0
!  (2)  2, 1         (5)  3, 1        (9)  4, 1
!  (3)  2, 2         (6)  3, 2       (10)  4, 2
!                    (7)  3, 3       (11)  4, 3
!                                    (12)  4, 4
! OM0    - Frequency of O1, deg./hour
! OMR    - Frequency of the FCN eigenfrequency, deg./hour
! G      - Gravimetric factors at DLAT
! GRESON - Resonance factor for gravimetric factors
! H      - LOVE-numbers h at DLAT
! HRESON - Resonance factor for the LOVE-number h(2,1)
! K      - LOVE-numbers k at DLAT
! KRESON - Resonance factor for the LOVE-number k(2,1)
! L      - SHIDA-numbers l at DLAT
! LRESON - Resonance factor for the SHIDA-number l(2,1)
! T      - Tilt factors at DLAT
! TRESON - Resonance factor for tilt factor t(2,1)
! Called routine ETLOVE computes latitude dependent elastic parameters
! References: WILHELM and ZUERN (1984), ZUERN and WILHELM (1984)
   IMPLICIT NONE
   CHARACTER(8) :: CUNIT
   INTEGER(4):: LP, IC,  I
   REAL(8) :: DLAT, DLON, GRAV, GRAVGC, GRAV19, AZ, DUDSON, DF,&
   GK(12), PK(12), GX(12), GY(12), GZ(12),&
   COL, SIL, SISIL, PSI, GCRADIUS, DR0, DR10, Q, QQ,&
   DC2, DC22, DC3, DC33, DC4, DC41, DC42, DC43,&
   COA, SIA, COCOA, SISIA, SI2A, SICOA, DFAK, POISSON,&
   COP, SIP, COCOP, SICOP, SISIP, TAP, TATAP,rspi,gspi,&
   OM0, OMR, G(12), L(12), H(12), K(12), T(12),&
   GRESON, LRESON, HRESON, KRESON, TRESON, & !PYTHAGOR,&
   C01=1.11803398874989d0,&         ! dsqrt(5.d0) /2.d0
   C11=0.726184377413891d0,&        ! 3.d0 * dsqrt(15.d0) /16.d0
   C22=2.59807621135332d0,&         ! 3.d0 * dsqrt(3.d0)  / 2.d0
   RADIAN=57.295779513082320d0,&
   RADSEC=0.2062648062470963d0
   REAL(4) :: HEIGHT
   LOGICAL(4) :: OUTALL,  GETAZIM
   CHARACTER(3) :: NR(12)
   DATA NR/'2,0', '2,1', '2,2', '3,0', '3,1', '3,2', '3,3', '4,0', '4,1', '4,2', '4,3', '4,4'/
   GETAZIM = .FALSE.
   CALL GEODESY (DLAT,DLON,HEIGHT,IC,AZ,COL,SIL,SISIL,PSI,COP,SIP,SISIP,SICOP,COCOP,&
   GRAV,DUDSON,DR0,GCRADIUS,OUTALL,LP,rspi,gspi)
!  COL, SIL - Cosine, Sine of the geodetic latitude
!  SISIL = SIL*SIL
!  PSI - Geocentric latitude, rad.
!  COP, SIP - Cosine, Sine of the geocentric latitude,
!  SISIP=SIP*SIP,    SICOP=SIP*COP,    COCOP=COP*COP
!  GRAV - Gravity, m/s**2
!  DUDSON - DOODSON's constant, m**2/s**2:
!  DR0 - see in GEODESY
!  GCRADIUS - Geocentric radius, m
   DR10   = GCRADIUS / DR0
   GRAVGC = GCRADIUS * GRAV    ! *m/s**2
   GRAV19 = GRAVGC * 1.d9    ! need only for IC=6
   DF     = RADSEC / GRAV    ! horiz. accelerat. ---> millisec of arc
! Geodetic coefficients for tidal potential, stored provisional in array GK:
   DC2 = DUDSON * DR10 ** 2
   DC3 = DC2 * DR10
   DC4 = DC3 * DR10
   GK(1) = DC2 * (0.5d0 - 1.5d0 * SISIP)
   GK(2) = DC2 * 2.d0 * SICOP
   GK(3) = DC2 * COCOP
   GK(4) = DC3 * C01 * SIP * (3.d0 - 5.d0 * SISIP)
   GK(5) = DC3 * C11 * COP * (1.d0 - 5.d0 * SISIP)
   GK(6) = DC3 * C22 * SIP * COCOP
   GK(7) = DC3 * COCOP * COP
   GK(8) = DC4 * 0.125d0 * ((35.d0 * SISIP - 30.d0) * SISIP + 3.d0)
   GK(9) = DC4 * 0.473473091d0 * SICOP * (6.d0 - 14.d0 * SISIP)
   GK(10) = DC4 * 0.777777778d0 * COCOP * (1.d0 - 7.d0 * SISIP)
   GK(11) = DC4 * 3.079201436d0 * SICOP*COCOP
   GK(12) = DC4 * COCOP * COCOP
   PK = 0.d0  ! All together
! Geodetic coefficients for acceleration vector orientated to sperical
! coordinate system, in GX (north), GY (east), GZ (upwards), nm/s**2.
   DC2 = DUDSON / DR0 * DR10 * 1.d9
   DC22 = DC2 * 2.d0
   DC3 = DC2 * DR10
   DC33 = DC3 * 3.d0
   DC4 = DC3 * DR10
   DC41 = DC4 * 0.473473091d0
   DC42 = DC4 * 0.777777778d0
   DC43 = DC4 * 3.079201436d0
   GX(1) = - DC2 * 3.d0 * SICOP
   GX(2) = DC22 * (COCOP - SISIP)
   GX(3) = -DC22 * SICOP
   GX(4) = DC3 * C01 * COP * (3.d0 - 15.d0 * SISIP)
   GX(5) = DC3 * C11 * SIP * (4.d0 - 15.d0 * COCOP)
   GX(6) = DC3 * C22 * COP * (1.d0 -  3.d0 * SISIP)
   GX(7) = - DC33 * SIP * COCOP
   GX(8) = - DC4 * SICOP * (7.5d0 - 17.5d0 * SISIP)
! in ETERNA21   0.125*(60.D0 + 140.D0*DSPSI**2)
! Here in ETERNA30           - 140...
! ETERNA21(ETGCOF) was corrected by me too
   GX(9) = DC41 * ((56.d0 * SISIP - 54.d0) * SISIP + 6.d0)
   GX(10) = -DC42 * SICOP * (16.d0 - 28.d0 * SISIP)
   GX(11) = DC43 * COCOP * (4.d0 * COCOP - 3.d0)
   GX(12) = -DC4 * 4.d0 * COCOP * SICOP
   GY(1) = 0.d0
   GY(2) = DC22 * SIP
   GY(3) = DC22 * COP
   GY(4) = 0.d0
   GY(5) = DC3 * C11 * (1.d0 - 5.d0 * SISIP)
   GY(6) = DC3 * C22 * 2.d0 * SICOP
   GY(7) = DC33 * COCOP
   GY(8) = 0.d0
   GY(9) = DC41 * SIP * (6.d0 - 14.d0 * SISIP)
   GY(10) = DC42 *COP * (2.d0 - 14.d0 * SISIP)
   GY(11) = DC43 * 3.d0 * SIP * COCOP
   GY(12) = DC4 * 4.d0 * COP * COCOP
   GZ(1) = DC2 * (1.d0 - 3.d0 * SISIP)
   GZ(2) = DC2 * 4.d0 * SICOP
   GZ(3) = DC22 * COCOP
   GZ(4) = DC33 * C01 * SIP * (3.d0 - 5.d0 * SISIP)
   GZ(5) = GY(5) * COP * 3.d0
   GZ(6) = GY(6) * COP * 1.5d0
   GZ(7) = GY(7) * COP
   GZ(8) = DC4 * (1.5d0 - (15.d0 - 17.5d0 * SISIP) * SISIP)
   GZ(9) = GY(9) * COP * 4.d0
   GZ(10) = GY(10) * COP * 2.d0
   GZ(11) = GY(11) * COP * 4.d0/3.d0
   GZ(12) = GY(12) * COP
!      DGK(1) =DC2*0.5D0*(1.D0-3.D0*DSPSI**2)
!      DGK(2) =DC2*2.D0*DSPSI*DCPSI
!      DGK(3) =DC2*DCPSI**2
!      DGK(4) =DC3*1.118033989D0*DSPSI*(3.D0-5.D0*DSPSI**2)
!      DGK(5) =DC3*0.726184378D0*DCPSI*(1.D0-5.D0*DSPSI**2)
!      DGK(6) =DC3*2.598076212D0*DSPSI*DCPSI**2
!      DGK(7) =DC3*DCPSI**3
!      DGK(8) =DC4*0.125000000D0*(3.D0-30.D0*DSPSI**2+35.D0*DSPSI**4)
!      DGK(9) =DC4*0.473473091D0*2.D0*DSPSI*DCPSI*(3.D0-7.D0*DSPSI**2)
!      DGK(10)=DC4*0.777777778D0*DCPSI**2*(1.D0-7.D0*DSPSI**2)
!      DGK(11)=DC4*3.079201436D0*DSPSI*DCPSI**3
!      DGK(12)=DC4*DCPSI**4
! Geodetic coefficients for acceleration vector orientated to ellipsoidal
! coordinate system in GX (north), GY (east) and GZ (upwards), nm/s**2.
   Q = SIL * COP - COL * SIP             ! sin(ellipsB - geocentrFI)
   COL = COL * COP + SIL * SIP             ! cos(ellipsB - geocentrFI)
   SIL = Q
   DO I = 1, 12
      Q = COL * GX(I) - SIL * GZ(I)
      GZ(I) = SIL * GX(I) + COL * GZ(I)     ! from Wentzel
!       t(I)  = SIL*GX(I) + COL*GZ(I)
!       gz(i) = t(i)*2.d0 - gz(i)         ! double the correction - it will be like in MARI
      GX(I) = Q
   END DO
   Q = (AZ + 180.d0) / RADIAN
   COA = dcos(Q)
   SIA = dsin(Q)
   IF (IC == 5 .OR. IC == 7) THEN        ! common for 2 cases
      SIA = -SIA
      COA = -COA
      COCOA = COA * COA
      SISIA = SIA * SIA
      SICOA = SIA * COA
      SI2A = dsin(2.d0 * Q)
      TAP = dtan(PSI)
      TATAP = TAP * TAP
      DFAK = 1.d9 / GRAVGC
   END IF
! Latitude dependent elastic parameters from WAHR-DEHANT-ZSCHAU model:
   CALL ETLOVE (DLAT,HEIGHT,OM0,OMR,G,H,K,L,T,GRESON,HRESON,KRESON,LRESON,TRESON,OUTALL,LP)
   SELECT CASE (IC)
    CASE (-1)         ! Potential
    CASE (0)          ! Gravity
      GK = GZ
      PK = 180.d0
    CASE (1)          ! Tilt
      GETAZIM = .TRUE.
      DO  I = 1, 12
         Q = GX(I) * COA
         QQ = -GY(I) * SIA
         GK(I) = PYTHAGOR(Q,QQ) * DF
         IF (QQ /= 0.d0 .OR. Q /= 0.d0) PK(I) = datan2(QQ,Q) * RADIAN
      END DO
    CASE (2)          ! Offset up
      DFAK = 1.d3 / GRAV
      DO  I = 1, 12
         GK(I) = GK(I) * H(I) * DFAK
      END DO
      CALL NOTEST (LP)
    CASE (3)          ! Offset horizontal
      GETAZIM = .TRUE.
      DFAK = 1.d3 * GCRADIUS / GRAV
      DO I = 1, 12
         Q = GX(I) * COA
         QQ = GY(I) * SIA
         GK(I) = L(I) * PYTHAGOR(QQ,Q) * DFAK
         PK(I) = 0.d0
         IF (Q /= 0.d0 .OR. QQ /= 0.d0) PK(I) = DATAN2(QQ,Q) * RADIAN
      END DO
      CALL NOTEST (LP)
      STOP '666'
    CASE (4)          ! Vertical Strain
! We use a spherical approximation for the vertical strain, i.e. eps(rr),
! and a Poisson ratio of 0.25 (see ZUERN and WILHELM 1984, p.282).
      POISSON = 0.25d0
      DFAK = 1.d9 * POISSON / (POISSON - 1.d0)
      Q = 6.d0
      DO I = 1, 12
         IF (I == 4) Q = 12.d0
         IF (I == 8) Q = 20.d0
         GK(I) = GK(I) * DFAK * (2.d0 * H(I) - Q * L(I)) / GRAVGC
      END DO
    CASE (5)      ! Horisontal Strain
      GETAZIM = .TRUE.
! Real part is stored in GX, imaginary part is stored in GY. Formulas were
! given by Dr. W. Zuern, BFO Schiltach (personal communication) and tested
! against horizontal strain computed (with lower precision) by program ETIDEL.
! Results agreed to 0.3% and 0.1 degree for most of the waves,
! except for 2N2 and L2 (deviation of 3%).
!-----------------------------------------------------------------
!     DST2=COCOP            DCC2=COCOP-SISIP
!     DCT2=SISIP            DC2T=SISIP-COCOP
!     DCSTS=-SICOA          DCOTT =1/tan(TETA)  =TAP
!     DSAZ2=SI2A=2*SICOA    DCOTT2=1/tan(2*TETA)=-dtan(2*PSI)
! !OK - verified with Wenzel-V.B. Nepoklonov
!-----------------------------------------------------------------
      Q = 3.d0 * SISIP - 1.d0
      GX(1) = (H(1) - L(1) * 6.d0 * (SISIP - COCOP) / Q) * COCOA + (H(1) - L(1) * 6.d0 * SISIP / Q) * SISIA !OK
      GY(1) = 0.d0
      Q = -2.d0 / DTAN(2.d0 * PSI)
      GX(2) = (H(2) - L(2) * 4.d0) * COCOA + (H(2) + L(2) * (TAP * Q -1.d0 / COCOP)) * SISIA !OK
      GY(2) = + L(2) * (Q - TAP) / COP * SI2A !OK
      GX(3) = (H(3) + L(3) * 2.d0 * (TATAP - 1.d0)) * COCOA + (H(3) + L(3) * (2.d0 * TATAP - 4.d0 / COCOP)) *SISIA !OK
      GY(3) = - L(3) * 2.d0 * TAP / COP * SI2A !OK
      Q = 5.d0 * SISIP - 3.d0
      GX(4) = (H(4) + L(4) * (33.d0 - 45.d0 * SISIP) / Q) *COCOA + (H(4) - L(4) * (1.d0 + 10.d0 * SISIP / Q)) *SISIA !OK
      GY(4) = 0.d0
      Q = 5.d0*SISIP - 1.d0
      GX(5) = (H(5) - L(5) * (1.d0 + (40.d0 * SISIP - 10.d0) / Q)) * COCOA + &
      (H(5) + L(5) * (TATAP - 1.d0 / COCOP - 10.d0 * SISIP / Q)) * SISIA !OK
      GY(5) = + L(5) * 10.d0 * SIP / Q ** SI2A !OK
      Q = 2.d0 * TATAP - 1.d0
      GX(6) = (H(6) + L(6) * (Q - 6.d0)) * COCOA + (H(6) + L(6) * (Q - 4.d0 / COCOP)) * SISIA !OK
      GY(6) = L(6) * 2.d0 * (TAP - 1.d0 / TAP) / COP * SI2A !OK
!             Q the same
      GX(7) = (H(7) + L(7) * 3.d0 * Q) * COCOA + (H(7) + L(7) * (3.d0 * TATAP - 9.d0 / COCOP)) * SISIA !OK
      GY(7) = -L(7) * 6.d0 * TAP / COP * SI2A !OK
      Q = (60.d0 * SISIP - 12.d0) / ((35.d0 * SISIP - 30.d0) * SISIP + 3.d0)
      GX(8) = (H(8) - L(8) * (16.d0 - Q)) * COCOA + (H(8) - L(8) * (4.d0 + Q)) * SISIA !OK
      GY(8) = 0.d0
      Q =  6.d0 / (7.d0 * SISIP - 3.d0)
      GX(9) = (H(9) - L(9) * (16.d0 - Q)) ** COCOA + (H(9) - L(9) * (4.d0 + Q)) * SISIA !OK
      GY(9) = L(9) / SIP * (3.d0 + Q) * SI2A       !OK
      Q = 12.d0 * SISIP / ((7.d0 * SISIP - 8.d0) * SISIP + 1.d0)
      GX(10) = (H(10) - L(10) * (16.d0 + Q)) ** COCOA + (H(10) - L(10) * (4.d0 - Q)) * SISIA !OK
      GY(10) = -L(10) * SIP / COCOP * (6.d0 - 24.d0 / (7.d0 * SISIP - 1.d0)) ** SI2A !OK
      Q = 6.d0 / COCOP
      GX(11) = (H(11) - L(11) * (16.d0 - Q)) * COCOA + (H(11) - L(11) * (4.d0 + Q)) ** SISIA !OK
      GY(11) = L(11) / SIP * (9.d0 - Q) * SI2A !OK
      Q = Q * 2.d0
      GX(12) = (H(12) - L(12) * (16.d0 - Q)) ** COCOA + (H(12) - L(12) * (4.d0 + Q)) ** SISIA !OK
      GY(12) = L(12) * SIP * Q * SI2A !OK
      DFAK = 1.d9 / GCRADIUS / GRAV
      DO I=1, 12
         GK(I) = GK(I) * PYTHAGOR(GX(I), GY(I)) * DFAK
         PK(I) = PK(I) + DATAN2(GY(I), GX(I)) * RADIAN
      END DO
    CASE (6)          ! Areal strain
! We use a spherical approximation for the areal strain,
! i.e. eps(t,t) + eps(l,l), (see ZUERN and WILHELM 1984, p. 282).
      Q = 6.d0
      DO I=1, 12
         IF (I == 4) Q = 12.d0
         IF (I == 8) Q = 20.d0
         GK(I) = GK(I) * (2.d0 * H(I) - Q * L(I)) / GRAV19
      END DO
    CASE (7)          ! Tidal shear stress of Earth's surface deformation, nstr
      GY(1) =   0.d0
      GY(2) = L(2) * (DTAN(2.d0 * PSI) - TAP) / COP
      GY(3) = - L(3) * 2.d0 * TAP / COP
      GY(4) = 0.d0
      GY(5) = L(5) / (50.d0 * SISIP - 10.d0) * SIP
      GY(6) = L(6) * 2.d0 * (TAP - 1.d0 / TAP) / COP
      GY(7) = - L(7) * 6.d0 * TAP / COP
      GY(8) = 0.d0
      GY(9) = L(9) * (3.d0 + 6.d0 / (7.d0 * SISIP - 3.d0)) / SIP
      GY(10) = - L(10) * (6.d0 - 24.d0 / (7.d0 * SISIP - 1.d0)) * SIP / COCOP
      GY(11) = L(11) * (9.d0 - 6.d0 / COCOP) / SIP
      GY(12) = L(12) * 12.d0 * SIP / COCOP
      DFAK = 1.d9 / GCRADIUS / GRAV * SI2A
      DO  I = 1, 12
         GK(I) = GK(I) * GY(I) * DFAK
      END DO
      CALL NOTEST (LP)
    CASE (8)          ! Volume strain
! We use a spherical approximation, i.e. eps(t,t)+eps(l,l).
! The total stress of the deformable surface of the Earth in 10**-9= nstr
      POISSON = 0.25d0
      DFAK = 1.d9 * (1.d0 - 2.d0 * POISSON) / (1.d0 - POISSON)
      Q = 6.d0
      DO  I = 1, 12
         IF (I == 4) Q = 12.d0
         IF (I == 8) Q = 20.d0
         GK(I) = GK(I) * DFAK * (2.d0 * H(I) - Q * L(I)) / GRAVGC
      END DO
    CASE (9)          ! Ocean tide
!         GK = GK/GRAV
      GK = 1.d0       ! uGal in amplitude and phase
   END SELECT
! Common loop for all components.
! For negative geodetic coefficients, use positive value and +180 deg to the phase.
   DO I = 1, 12
      IF (GK(I) < 0.d0) THEN
         GK(I) = - GK(I)
         PK(I) = PK(I) + 180.d0
         IF (PK(I) < 0.d0)  PK(I) = PK(I) + 360.d0
      END IF
   END DO
! Print geodetic coefficients:
   IF (OUTALL) THEN
      WRITE (LP,"(8X,'GEODETIC COEFFICIENTS AND PHASES FOR COMPONENT',I3)") IC
      IF (GETAZIM)  WRITE (LP,"(9X,'in AZIMUTH',F9.4,' Deg.')")  AZ
      WRITE (LP,"(' GC',A4,F14.5,A9,F16.6,' Deg.'/(' GC',A4,F14.5,A9,F16.6))")&
      NR(1), GK(1), CUNIT, PK(1), (NR(I), GK(I), ' ', PK(I), I = 2, 12)
   END IF
   RETURN
END

SUBROUTINE NOTEST (LP)
   INTEGER(4) :: LP
   CHARACTER(LEN=:), ALLOCATABLE :: LINE
   LINE = 'This component has never been tested !!!'
   WRITE (LP, "(' *** ',A40)")  LINE
   RETURN
END

SUBROUTINE ETASTE (MODEL,DLON,CMOMINIT,DAS,DASP,DTUJD,DTA,&
&OUTALL,LP)
! Version 910101  (CREATION 880130 BY H.-G.WENZEL)

! ASTRONOMICAL ELEMENTS FOR A SPECIFIC EPOCH GIVEN IN UTC

! Reference:
!   Wenzel, H.-G. 1976. Zur Genauigkeit von gravimetrischen
!   Erdegezeitenbeobachtungen. Wissenschaftliche Arbeiten der Lehrstuehle
!   fuer Geodaesie, Photogrammetrie und Kartographie an der technischen
!   Universitaet Hannover Nr. 67, Hannover 1976

!  MODEL - Tidal Potential Model:
!          'C'  - CTED   1973 tidal potential
!          'T'  - TAMURA 1987 tidal potential
!   DLON - Ellipsoidal Longitude of the Station, Deg.
! CMOMINIT - Start epoch (UTC)
!  DTUJD - Julian Date for Start Epoch
!    DTA - Difference TDT-UTC, s
!     LP - Output Unit

! Output:
! DAS(1...8), Deg.:
! DAS(1)  Tau Mean MOONTIME
! DAS(2)  S   Mean LONGITUDE of the MOON
! DAS(3)  H   Mean longitude of the SUN
! DAS(4)  P   Mean longitude of the PERIGEE of the MOON's orbit
! DAS(5)  N   Negative mean LONGITUDE of the ASCENDING NODE of the MOON
! DAS(6)  P1  Mean longitude of the PERIGEE of the SUN's orbit
! DAS(7)  JU  Period of JUPITER's opposition (Tamura 1987 development)
! DAS(8)  VE  Period of VENUS's  conjunction (ibid)

! DASP(1...8): Time derivatives of the corresponding variables DAS per HOUR

   Implicit none
   CHARACTER(21) :: CMOMINIT
   INTEGER(4) ::  LP,  I
   REAL(8) :: DTA
   REAL(8) :: DLON, DAS(8), DASP(8), DTUJD,&
   &TH, TUT19, TUT20, DAL, DALP, CENT,&
   &DT19, DT20, DT2, DT3, DT40, DT29, DT59,&
   &DS, DSP, DH, DHP, DDS, DDSP, DDH, DDHP,&
   &DRAD=0.0174532925199433d0
   CHARACTER(1) :: MODEL
   LOGICAL(4) :: OUTALL

! EPOCH TUT19 IN JULIAN CENTURIES REFERRING TO 1. JANUARY 1900
!       TUT20                               TO 1. JANUARY 2000 12h
   TUT19 = (DTUJD-2415020.d0)/36525.d0
   TUT20 = TUT19 - 1.d0
   DT19  = TUT19 + DTA/3155760000.d0
   DT20  = DT19  - 1.d0

   READ (CMOMINIT(11:12),"(F2.0)")  TH
   IF (OUTALL)  WRITE (LP,01) CMOMINIT,DTUJD,DTA
01 FORMAT (/&
   &' ASTRONOMIC ELEMENTS FOR INITIAL EPOCH',A23,' UTC'/&
   &' JULIAN DATE',F12.1,12X,'CORRECTION  UTC---->DT19',F9.2,' s')

   DT2  = DT19*DT19
   DT3  = DT2 *DT19
   CENT = 1.d0 / 876600.d0     ! 876600 = 24*36525

   IF (MODEL.EQ.'C') THEN    ! Melchior, p. 35
      IF (OUTALL)  WRITE (LP,03)
03    FORMAT ('   BROWN''S FORMULAE FOR THE MOON'/&
      &' NEWCOMB''S FORMULAE FOR THE SUN'/&
      &'  TAMURA''S FORMULAE FOR JUPITER AND VENUS')
! Ernest William Brown (November 29 1866 July 22 1938 )
! Brown, E.W., 1919: Tables of the Motion of the Moon, 3 vol.,
! Yale University Press, New Haven, Connecticut, 151 pp.
! Named at the XIIIth GA of the IAU in 1967 and based on the ILE
! with the new (1964) system of astronomical constants and some corrections
! to terms in Brown's lunar theory. This version of the ILE was tabulated in
! the ephemerides from 1968 through 1971. Serious flaws in ET1 were evident
! by 1970.

      DAS(2) = 270.434164d0 + 481267.8831417d0*DT19 - 0.0011333d0*DT2&
      &+ 0.0000019d0*DT3
      DAS(3) = 279.696678d0 +  36000.7689250d0*DT19 + 0.0003025d0*DT2
      DAS(4) = 334.329556d0 +   4069.0340333d0*DT19 - 0.010325d0*DT2&
      &- 0.0000125d0*DT3
      DAS(5) = 100.816725d0 +   1934.1420083d0*DT19 - 0.0020778d0*DT2&
      &- 0.0000022d0*DT3
      DAS(6) = 281.220833d0 +      1.719175d0*DT19  + 0.0004528d0*DT2&
      &+ 0.0000033d0*DT3
      DAS(1) = DAS(3) - DAS(2) + DLON + TH*15.d0

      DASP(2) = 0.54901652195037d0 - 0.258575d-8*DT19 + 0.646d-11*DT2
      DASP(3) = 0.04106863897444d0 + 0.069020d-8*DT19
      DASP(4) = 0.00464183667960d0 - 2.355692d-8*DT19 - 4.278d-11*DT2
      DASP(5) = 0.00220641342494d0 - 0.474054d-8*DT19 - 0.760d-11*DT2
      DASP(6) = 0.00000196118526d0 + 0.103303d-8*DT19 + 1.141d-11*DT2
      DASP(1) = DASP(3) - DASP(2) + 15.d0
   ELSE
      IF (OUTALL)  WRITE (LP,"(' TAMURA''S 1987 FORMULAE'/)")
      DT2  = TUT20 *TUT20
      DAL  = 280.4606184d0 + 36000.7700536d0*TUT20 + 0.00038793d0*DT2&
      &- 0.0000000258d0*DT2*TUT20
      DALP = (36000.7700536d0 + 0.00038793d0*TUT20 * 2.d0&
      &- 3.d0*0.0000000258d0*DT2) * CENT

      DT2  = DT20 * DT20
      DT40 = DT20 * 2.d0
      DT29 = (DT20*133.d0 + 29.d0) * DRAD
      DT59 = (DT20*19.d0 + 159.d0) * DRAD
      DS   = 218.3166560d0 + 481267.881342d0*DT20 - 0.001330d0*DT2
      DSP  =         CENT * (481267.881342d0      - 0.001330d0*DT40)
      DH   = 280.4664490d0 + 36000.769822d0*DT20  + 0.0003036d0*DT2
      DHP  =         CENT * (36000.769822d0       + 0.0003036d0*DT40)
      DDS  =   0.0040d0 * dcos(DT29)
      DDSP = (-0.0040d0 * dsin(DT29) *133.d0 * DRAD) * CENT
      DDH  =   0.0018d0 * dcos(DT59)
      DDHP = (-0.0018d0 * dsin(DT59) * 19.d0 * DRAD) * CENT
!                write (*,*)  'th  ',th
!                write (*,*)  'dal ',dal
!                write (*,*)  'ds  ',ds
!                write (*,*)  'dlon',dlon
      DAS(1) = DAL - DS + DLON + TH*15.d0
!                write (*,*)  'tau ',das(1)
!                write (*,*)  ' '
!                read (*,*)
      DAS(2) = DS + DDS
      DAS(3) = DH + DDH
      DAS(4) = 83.353243d0  + 4069.013711d0*DT20 - 0.010324d0*DT2
      DAS(5) = 234.955444d0 + 1934.136185d0*DT20 - 0.002076d0*DT2
      DAS(6) = 282.937348d0 +    1.719533d0*DT20 + 0.0004597d0*DT2

! SPEEDS, Deg./Hour
      DASP(1) = DALP - DSP + 15.d0
      DASP(2) = DSP + DDSP
      DASP(3) = DHP + DDHP
      DASP(4) = (4069.013711d0 - 0.0103240d0*DT40) * CENT
      DASP(5) = (1934.136185d0 - 0.0020760d0*DT40) * CENT
      DASP(6) =    (1.719533d0 + 0.0004597d0*DT40) * CENT
   END IF

! JUPITER'S AND VENUS'S arguments from Tamura's 1987 formulae for both models
   DAS(7)  = 248.1d0 + 32964.47d0*DT20
   DAS(8)  =  81.5d0 + 22518.44d0*DT20
   DASP(7) = 32964.47d0 * CENT
   DASP(8) = 22518.44d0 * CENT

   DO  I=1,8
      DAS(I) = dmod(DAS(I),360.d0)
      IF (DAS(I).LT.0.d0)  DAS(I) = DAS(I) + 360.d0
   END DO

   IF (OUTALL)  WRITE (LP,05) (DAS(I),DASP(I), I=1,8)
05 FORMAT (' local Moontime        TAU',F20.11,' Deg. ',F18.11,&
   &' Deg./Hour'/&
   &' lunar longitude       S  ',F20.11,   6X,   F18.11/&
   &' solar longitude       H  ',F20.11,   6X,   F18.11/&
   &' lunar perigee longit. P  ',F20.11,   6X,   F18.11/&
   &' lunar node longitude  N  ',F20.11,   6X,   F18.11/&
   &' solar perigee longit. P1 ',F20.11,   6X,   F18.11/&
   &' JUPITER opposition       ',F20.11,   6X,   F18.11/&
   &' VENUS  conjunction       ',F20.11,   6X,   F18.11/)
!      Venus   longitude    (in ETERNA 3.3 output - F08)
!      Jupiter longitude    (in ETERNA 3.3 output - F10)
! in ETERNA 3.3:   F07 - Mercury, F09 - Mars, and F11- Saturn
! In ETERNA 3.0 Wenzel tells:
! DAS(7)  JU  Period of JUPITER's opposition (Tamura 1987 development)
! DAS(8)  VE  Period of VENUS'   conjunction (ibid)
! So, they are not longitudes, in version 3.0 !!!
! And they cannot be in degrees (though Wenzel writes "DEG." in their format!
   RETURN
END

subroutine opewav (nw, &                        ! wave number (out)
                   formatted_wave_filename, &   ! Formatted wave file
                   binary_wave_filename, &      ! Binary wave file
                   exis14, &                    ! File existence yes/no
                   prwave, &                    !
                   iun4, &                      ! Formatted file file number (in)
                   iun14, &                     ! Binary file number (in)
                   lp)                          ! Recording file number (in)
   implicit none
   integer(4), intent(out) :: nw, &             !
                              iun4, &           !
                              iun14, &          !
                              lp                !
   integer(4) :: l                              !
   integer(2) :: j                              !

   character(*), intent(in) :: formatted_wave_filename, binary_wave_filename 
   character(1) :: prwave
   character(len=:), allocatable :: act14, miss
   character(80) :: line
   logical(4) :: exis14, exis4

   act14='read'
   miss='File "Tide Potential Development" Missing'
   inquire(file = binary_wave_filename, exist = exis14)
   if(exis14 .eqv. .true.) then
      open(unit = iun14, file = binary_wave_filename, form = 'unformatted', status = 'old', action = 'read')
      read (iun14) line
      do  j = 1, 1000              ! re-writing comments till 'C****'
         read(iun14)  line
         if (prwave .eq. 'Y')  write (lp,"(a81)")  line
         if (line(:5) .eq. 'C****') exit
      end do
      read (iun14)  nw
   else
      inquire(file = formatted_wave_filename, exist = exis4)
      if(exis4 .eqv. .true.) then
         open(unit = iun4, file = formatted_wave_filename, status = 'old', action = 'read')
         l = index(formatted_wave_filename, '.')
         open(unit = iun14, file = formatted_wave_filename(1:l - 2)//'B'//formatted_wave_filename(l:), &
         form = 'unformatted', status = 'new', action = 'write')
         read (iun4, "(a80)") line
         write (iun14) line
         do  j = 1, 1000              ! re-writing comments till 'C****'
            read(iun4,'(a80)')  line
            write (iun14)  line
            if (prwave .eq. 'Y')  write (lp,"(a81)")  line
            if (line(:5) .eq. 'C****') exit
         end do
         read  (iun4,"(i5)") nw
         write (iun14) nw
      else
         print *, 'File '//formatted_wave_filename//' not found!'
         stop
      end if
   end if
   return
end subroutine

SUBROUTINE GEODESY (DLAT,DLON,HEIGHT,IC,AZ,&
&COL,SIL,SISIL,PSI,COP,SIP,SISIP,SICOP,COCOP,&
&GRAV,DUDSON,DR0,GCRADIUS,OUTALL,LP,rspi,gspi)
!                         ---> <------------------ -------->
!     DLAT - Ellipsoidal latitude, degrees
!     DLON - Ellipsoidal (=Geocentric) longitude, degrees
!   HEIGHT - Altitude, m
!   OUTALL =.TRU. to output information into LP
! At return:
! COL, SIL - Cosine, Sine of the geodetic latitude
!    SISIL = SIL*SIL
!      PSI - Geocentric latitude, rad.
! COP, SIP - Cosine, Sine of the geocentric latitude,
! SISIP=SIP*SIP,    SICOP=SIP*COP,    COCOP=COP*COP
!     GRAV - Gravity, m/s**2
!   DUDSON - DOODSON's constant, m**2/s**2:
!      DR0 - see below
! GCRADIUS - Geocentric radius, m

   Implicit none
   INTEGER(4) :: IC, LP
   REAL(8) ::  DLAT, DLON, GRAV, AZ, EXCTR, DUDSON, GCRADIUS,&
   &FLATT, COL, SIL, SISIL,&
   &PSI, DR0, Q, QQ, COP, SIP, COCOP, SICOP, SISIP,&
   &RADIAN=57.295779513082320d0,&
   &SECRAD=4.848136811095360d-6
   REAL(4) :: HEIGHT
!     INTEGER*2   IPRINT/1/
   LOGICAL(4) :: OUTALL
! Parameters of Geodetic Reference System 1980:
   REAL(8) :: GEORAD=6378136.6d0,&    ! major semi axis, m
!            GEORAD/6378136.d0/,     !    from ETERNA 3.3
!            GEORAD/6378140.d0/,     ! In CONSTS.for ---> MARI.exe  (2008, July)
   &ALFA=298.25642d0,&     ! IERS 2003 Technical Notes
!    1       EXCTR/6.6943800229d-3/, ! square of first excentricity
!    1       EXCTR/6.6944000000d-3/, !    from ETERNA 3.3
!    1       EXCTR/6.6943797861d-3   ! (298.257222d0) In CONSTS.for
   &DEGM=3.986004418d14,&  ! geocentric gravit. constant, mm*3/s**2 (CONSTS)
!                  3.986004418d14 m**3/s**2  from IERS-92
   &rspi,gspi,&
! Astronomical parameters I.A.U. 1984
   &PARLAX=3422.448d0,&     ! Moon parallax            CONSTS: the same)
   &DMU=0.0123000383       ! Mass Ratio Moon/Earth    CONSTS: the same)

   FLATT =  1.d0 / ALFA
   EXCTR = (2.d0 - FLATT) *FLATT  ! 0.006694380025

   SIL   = DLAT/RADIAN
   COL   = dcos(SIL)
   SIL   = dsin(SIL)
   SISIL = SIL*SIL

! Normal gravity, m/s**2
   Q = dsqrt(1.d0-EXCTR*SISIL)
   IF (GRAV.LT.9.5d0)  GRAV = 9.78032677d0&
   &* (1.d0 + 0.00193185138639d0*SISIL) / Q - HEIGHT*0.3086d-5
!      978 032.677*(1 + 0.0052790414 sinsir**2 + 0.0000232718 sinsir**4 +
!                      + 0.0000001262 sinsir**6 + 0.0000000007sinsir**8 )

! Ellipsoidal curvature radius Q, m
   Q  = GEORAD/ Q    ! (=Ellipsoidal curvature radius)
   QQ = Q*(1.d0-EXCTR) + HEIGHT

! Geocentric latitude PSI, rad.
   PSI = datan((QQ*SIL) / ((Q+HEIGHT)*COL))

! Geocentric radius GCRADIUS, m
!*      GCRADIUS = dsqrt(((Q+HEIGHT)*COL)**2 + QQ*QQ*SISIL)
   GCRADIUS=rspi
! DOODSON's constant, m**2/s**2:
   DR0 = GEORAD * (1.d0 -&
   &(((55.d0/1296.d0*EXCTR + 5.d0/72.d0)*EXCTR + 1.d0/6.d0)*EXCTR))
   DUDSON = DR0*DR0 * 0.75d0*DEGM*DMU * (PARLAX*SECRAD/GEORAD)**3
   grav=0.d0
   grav=gspi
!     IF (OUTALL.AND.IPRINT.GT.0) THEN
   IF (OUTALL) THEN
      WRITE (LP,66)  GEORAD,ALFA,FLATT,EXCTR,DEGM
66    FORMAT(/&
      &8X,'GEODETIC PARAMETERS (Geodetic Reference System 1980)'/&
      &' Major semi axis',        F35.1,'  m'/&
      &' Flattening           1/',F12.8,' =',F15.9/&
      &6X,'(First excentricity)**2',F26.11/&
      &' Geocentric gravitat. constant',-14PF21.7,' e+14 m**3/s**2'/)
      WRITE (LP,106)  DLAT,PSI*RADIAN,DLON,HEIGHT,GRAV,GCRADIUS,IC,AZ
106   FORMAT (/8X,'STATION PARAMETERS'/&
      &' Latitude',                    F41.6,' deg'/&
      &' Geocentric latitude',         F30.6,' deg'/&
      &' Longitude',                   F40.6,' deg'/&
      &' Height',                      F40.3,'    m'/&
      &' Gravity',                     F42.6,' m/s**2'/&
      &' Geocentric radius (+height)', F19.3,'    m'/&
      &' Component of observations',   I17/&
      &' Azimuth from north direction',F21.6,' deg')
      WRITE (LP,146)  PARLAX,DMU,DUDSON
146   FORMAT (/8X,'ASTRONOMIC CONSTANTS (International. Astronomic',&
      &' Union 1984)'/&
      &' Moons mean sine parallax',F27.8/&
      &' Mass relation Moon/Earth',F27.8/&
      &' DOODSONs constant',       F34.8,' m**2/s**2'/) ! 2.627689 m**2/s**2
   END IF

! Functions of geocentric latitude:
   COP   = dcos(PSI)
   SIP   = dsin(PSI)
   SISIP = SIP*SIP
   SICOP = SIP*COP
   COCOP = COP*COP

   RETURN
END

SUBROUTINE ETLOVE (DLAT,HEIGHT,OM0,OMR,GLAT,HLAT,KLAT,LLAT,TLAT,&
&GRESON,HRESON,KRESON,LRESON,TRESON,OUTALL,LP)
!                        <--------------------------------- -------->
! The routine computes latitude dependent LOVE-numbers H and K,
! SHIDA-numbers DL, gravimeter factors DG and tilt factors DT
! using the WAHR-DEHANT-ZSCHAU model. Note: the latitude dependency is not
! given for all constituents in the WAHR-DEHANT-ZSCHAU model !!!!!!
! Reference:  DEHANT (1987), WAHR (1981), ZSCHAU and WANG (1987)

! The DIMENSION 12 is for the different degree and order constituents.

! Body tide amplitude factors for WAHR-DEHANT-ZSCHAU model.
! The NDFW resonance is approximated by
!    G(RES) = GLAT - GRESON*(DOM - OM0)/(OMR - DOM).
! Similar equations hold for the other parameters.

! Gravimetric amplitude factors, LOVE numbers h and k for degree 0...3 have
! been taken from DEHANT (1987), Table 7, 8 and 9 for an elliptical, uniformly
! rotating, oceanless Earth with liquid outer core and inelastic mantle
! (PREM Earth model with inelastic mantle from ZSCHAU) and for the 4th degree
! from DEHANT et. al (1989), Table 6). The resonance factors GRESON have been
! computed to fit the difference between body tide amplitude factors at O1 and
! PSI1 from DEHANT (1987), PREM model with elastic mantle (Table 1-3).
! The NDFW resonance frequency is 15.073729 deg./hour = 1.004915267 CPD UT,
! taken from WAHR (1981) because it is not given in DEHANT's papers.

! LP   - Printer unit
! IPRINT - Printout parameter (0 or 1) for the computed LOVE- and SHIDA-numbers
! DLAT   - Ellipsoidal latitude, deg
! HEIGHT   - Ellipsoidal height, m

! OM0    - Frequency of O1, deg./hour
! OMR    - Frequency of the FCN eigenfrequency, deg./hour
! GLAT   - Gravimetric factors at DLAT
! GRESON - Resonance factor for gravimetric factors
! HLAT   - LOVE-numbers h at DLAT
! HRESON - Resonance factor for the LOVE-number h(2,1)
! KLAT   - LOVE-numbers k at DLAT
! KRESON - Resonance factor for the LOVE-number k(2,1)
! LLAT   - SHIDA-numbers l at DLAT
! LRESON - Resonance factor for the SHIDA-number l(2,1)
! TLAT   - Tilt factors at DLAT
! TRESON - Resonance factor for tilt factor t(2,1)

   Implicit none
   INTEGER(4) :: LP,  I, L, M, IPRINT=0            ! (0=NO, 1=YES)
   LOGICAL(4) :: OUTALL
   REAL(4) :: HEIGHT
   REAL(8) :: DLAT, COL, SIL, DN, PSI, THET, CT, CTCT, OM0, OMR,&
   &GLAT(12), LLAT(12), HLAT(12), KLAT(12), TLAT(12),&
   &GRESON,   LRESON,   HRESON,   KRESON,   TRESON,&
   &RADIAN=57.295779513082320d0
! Parameters of Geodetic Reference System 1980:
   REAL(8) :: DEA=6378136.6d0, DEE=0.006694398d0
!                             ^ square of first excentricity

! The following values are concerning the elastic Earth model for the
! different degree and order constituents.
! LOVE numbers:
   REAL(8) :: G0(12), GP(12), GM(12), H0(12), HP(12),  HM(12),&
   &K0(12), KP(12), KM(12),&
! SHIDA-numbers:
   &DL0(12), DLP(12), DLM(12), DLATP(12), DLATM(12)

! LOVE numbers:
   DATA G0   /1.1576d0,  1.1542d0, 1.1600d0, 4*1.0728d0, 5*1.0363d0/
   DATA GP  /-0.0016d0, -0.0018d0,-0.0010d0,&
   &0.d0,      0.d0,     0.d0,    -0.0010d0,&
   &0.d0,      0.d0,     0.d0,     0.d0,    -0.000315d0/
   DATA GM   /0.0054d0,  11*0.d0/
   DATA H0   /0.6165d0,  0.6069d0, 0.6133d0, 4*0.2946d0, 5*0.1807d0/
   DATA HP   /0.0007d0,  0.0007d0, 0.0005d0,&
   &0.d0,      0.d0,     0.d0,     0.0003d0,&
   &0.d0,      0.d0,     0.d0,     0.d0,     0.00015d0/
   DATA HM   /0.0018d0,  11*0.d0/
   DATA K0   /0.3068d0,  0.3009d0, 0.3034d0, 4*0.0942d0, 5*0.0427d0/
   DATA KP   /0.0015d0,  0.0014d0, 0.0009d0,&
   &0.d0,      0.d0,     0.d0,     0.0007d0,&
   &0.d0,      0.d0,     0.d0,     0.d0,     0.00066d0/
   DATA KM  /-0.0004d0,  11*0.d0/
! SHIDA-numbers:
   DATA DL0  /0.0840d0, 0.0841d0, 0.0852d0,  4*0.0149d0, 5*0.0100d0/
   DATA DLP /-0.002D0, -0.002D0, -0.001D0,   9*0.d0/
   DATA DLM   /12*0.d0/
   DATA DLATP /12*0.d0/
   DATA DLATM /12*0.d0/

! Resonance frequency and resonance factors:
   OM0    = 13.943036D0
   OMR    = 15.073729D0
   GRESON = -0.000625d0
   HRESON = -0.002505d0
   KRESON = -0.001261d0
   LRESON =  0.0000781d0

! Cos and sin of ellipsoidal latitude
   SIL = DLAT/RADIAN
   COL = dcos(SIL)
   SIL = dsin(SIL)

! Ellipsoidal curvature radius DN, m
   DN = DEA/dsqrt(1.d0-DEE*SIL**2)

! Geocentric latitude PSI, deg.:
   PSI  = RADIAN * datan(((DN*(1.d0-DEE)+HEIGHT)*SIL) /&
   &((DN+HEIGHT)*COL))
   THET = 90.d0-PSI
   CT   = dcos(THET/RADIAN)
   CTCT = CT*CT
   DLATP(1)  = 0.335410d0 * ((35.d0*CTCT-30.d0)*CTCT + 3.d0) /&
   &(3.d0*CTCT-1.d0)
   DLATM(1)  = 0.894427d0 / (3.d0*CTCT - 1.d0)
   DLATP(2)  = 0.612372d0 * (7.d0*CTCT - 3.d0)
   DLATP(3)  = 0.866025d0 * (7.d0*CTCT - 1.d0)
   DLATP(7)  = 0.829156d0 * (9.d0*CTCT - 1.d0)
   DLATP(12) = 0.806226d0 *(11.d0*CTCT - 1.d0)

   DO  I=1,12
      GLAT(I) =  G0(I) +  GP(I)*DLATP(I) +  GM(I)*DLATM(I)
      HLAT(I) =  H0(I) +  HP(I)*DLATP(I) +  HM(I)*DLATM(I)
      KLAT(I) =  K0(I) +  KP(I)*DLATP(I) +  KM(I)*DLATM(I)
      LLAT(I) = DL0(I) + DLP(I)*DLATP(I) + DLM(I)*DLATM(I)
      TLAT(I) = 1.d0 + KLAT(I) - HLAT(I)
   END DO
   TRESON = KRESON - HRESON

   IF (OUTALL.AND.IPRINT.GT.0) THEN
      CT   = OM0 / 15.d0
      CTCT = OMR / 15.d0
      WRITE (LP,7001)  OM0,CT,OMR,CTCT,&
      &GRESON,HRESON,KRESON,LRESON,TRESON
7001  FORMAT(/&
      &' Latitude dependent parameters for an elliptical, rotating,'/&
      &' inelastic and oceanless Earth from WAHR-DEHANT-ZSCHAU model.'/&
      &'    frequency of wave O1:',F10.6,' deg/hour',F15.7,'cycle/day'/&
      &'    resonance frequency :',F10.6,' deg/hour',F15.7,'cycle/day'//&
      &'    resonance factor for G:',F10.6/&
      &21X,'for h:',F10.6/&
      &21X,'for k:',F10.6/&
      &21X,'for l:',F10.6/&
      &21X,'for T:',F10.6)
      WRITE (LP,7002)  DLAT
7002  FORMAT&
      &(/4X,'ELASTIC FACTORS for ellipsoidal latitude',F9.4,' deg:'/&
      &17X,'Gravim.'/&
      &18X,'delta      LOVE      LOVE     SHlDA     Tilt'/&
      &'   degree  order    G         h         k         l        T')
      I = 0
      DO  L=2,4
         DO  M=0,L
            I = I + 1
            WRITE (LP,"(2I7,5F10.6)")&
            &L,M,GLAT(I),HLAT(I),KLAT(I),LLAT(I),TLAT(I)
         END DO
         WRITE (LP,*) ' '
      END DO
   END IF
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

SUBROUTINE ERRMOMENT (CMOM,ERROR)
   Implicit none
   CHARACTER(21) :: CMOM
   LOGICAL(4) ::    ERROR
   INTEGER(4) ::    IDUMMY4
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

LOGICAL(4) FUNCTION EXITLI ()
!               ===============
   Implicit none
   INTEGER(4) ::   IDUMMY4

   EXITLI =.TRUE.

!*      IDUMMY4 = messageboxqq
!*     1        ('Begin computation?   ( "No" = Repeat settings)'C,
!*     2         'End of Parameters Setting'C,
!*     3          MB$YESNOCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONQUESTION)
!*	IDUMMY4=MB$IDYES
!*      IF (IDUMMY4.EQ.MB$IDYES)  EXITLI = .TRUE.
!*	IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
!                                       --------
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
      STOP 'Trap in GETTIM0'
   END SELECT
   CMOM(5:21) = ' 0101 0000'
!                     write (*,*) 'cmom=',cmom
   CALL CHTIM (CMOM,MAGNO,ERROR,JD45,IVREM,GETTIM0)
!          -----                  <-no need->
   GETTIM0 = GETTIM0 - 86400000.d0
   RETURN
END

FUNCTION SUFFIX (FILNAM,SUFF)
! The point can be absent in FILNAM but must be in SUFF.
   Implicit none
   CHARACTER(1000) :: SUFFIX
   CHARACTER*(*) FILNAM
   CHARACTER*(*) SUFF
   LOGICAL(4) ::     TRU
   INTEGER(2) ::     MP, NP, K, MF, MT, NF, NT
   CHARACTER(3) ::   EXT

   TRU=.TRUE.

   MF = len(FILNAM)
   MT = len_trim(FILNAM)
! MP - Position of the last point in FILNAM
   MP = index(FILNAM,'.',TRU)
   IF (MP.LE.0) THEN
      MP = MT + 1
      MT = MT + 1
      FILNAM(MT:MT) = '.'
   END IF

   NF = len(SUFF)
   NT = len_trim(SUFF)
! NP - Position of the point in SUFF
   NP  = index(SUFF,'.')
   K   = min0(MP-1,MF-3-NP)
   EXT = FILNAM(MP+1:)
   IF (NP.LT.NF-4.AND.SUFF(NP+1:).NE.' ')  EXT = SUFF(NP+1:)
   SUFFIX = FILNAM(1:K)//SUFF(1:NP)//EXT
   RETURN
END FUNCTION

end module routines