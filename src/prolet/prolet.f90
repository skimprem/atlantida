PROGRAM PROLET
!            P R O L E T
! 2 - ВЕРТИКАЛЬНЫЕ СМЕЩЕНИЯ
! 3 - СМЕЩЕНИЯ SN
! 4 - СМЕЩЕНИЯ WE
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

IMPLICIT NONE
INTEGER(4) ::     MAXW,      MAXGR,     MAXOCN
PARAMETER    (MAXW=1200, MAXGR=512, MAXOCN=15)

REAL(8) :: AMPLW1(MAXW),AMPLW(MAXW),FAZEW(MAXW),FREQW(MAXW),&
BODYW(MAXW),AZIM=0.d0, GRAV, DC, SIROTA, DOLGOT,FAZSM(MAXW),&
TIDEGR, TIDE, TIDEBODY, TIDEOCN,TIDEGRS,HSM(MAXW),HS(MAXW),&
TM, JDINIT, JD, D1,GE,FAZS,SPI,PTN,TIDE1,FAZSMM(MAXW),&
TIM0, GETTIM0, DLIT, STEP, TIM, TIMSTA, TOUT,&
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
CHARACTER(12) ::  PUNKT
CHARACTER(48) ::  FILNAM(4)
!                   1) INPUT Wave groups       3) OUTPUT for SEAMER
!                   2) The same for OcLoadCor  4) OUTPUT Messages
CHARACTER(260) :: FULLPATH
CHARACTER(21) ::  CMOMINIT, CMOM
CHARACTER(30) ::  SAPKA
character(1000) :: arg
character(len=:), allocatable :: ini_filename, grw_filename, common_files_path 
LOGICAL(4) ::    OUTALL, ERROR

! Получение необходимых аргументов из коммандной строки
! и присвоение переменным путей к исходным файлам
i = 0
do while(i < command_argument_count())
   i = i + 1
   call get_command_argument(i, arg)
   select case(arg)
   case('--ini')                          ! Путь к файлу INI
      i = i + 1                           ! с параметрами
      call get_command_argument(i, arg)   !
      ini_filename = trim(adjustl(arg))         ! 
   case('--grw')                          ! Путь к файлу *.grw
      i = i + 1                           !
      call get_command_argument(i, arg)   !
      grw_filename = trim(adjustl(arg))   !
   case('--common')                       ! Путь к директории с файлами:
      i = i + 1                           ! Delta_T.dat
      call get_command_argument(i, arg)   ! WAVE-B.LST
      common_files_path = trim(adjustl(arg)) !
   end select
end do

! By default:
! DATA  FILNAM/'Ledovo.grw',  ' ',&
! &'RESULTS.dat', 'PROTOCOL.prn'/,&
! &PUNKT/'Protvino'/, SIROTA/54.86667/, DOLGOT/37.2166/,&
! &OCNOUT/'N'/, HEIGHT/120./,&
! &CMOMINIT/'2008 0601 0000'/, DLIT/31.d0/, STEP/60.d0/
CHEOF='-EOF-'
LINE=' '
CHARN='N'
CHART='T'
MODEL='TAMU'
BLANK4=' '
CUNIT='nm/s**2'
! FILINI='PROLET.INI'
FULLPATH=' '
SAPKA='Body+Ocean     BODY      Ocean'
OUTALL=.TRUE.
D1=2.63358352855
GE=9.79828685
CONDEF=42.140835
CALL BEGIN (FILNAM,ini_filename,grw_filename,PUNKT,SIROTA,DOLGOT,HEIGHT,OCNOUT,&
CMOMINIT,DLIT,STEP,NRES,MAXGR,NGR,MAXOCN,NWOCN,IYC,FULLPATH,LENPATH,MGRW,MOUT,LP,KODSM)
SPI=(SIROTA*DVAPI)/360.d0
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
CALL ETPOTA (MODEL,SIROTA,DOLGOT,HEIGHT,GRAV,AZIM,IC,CMOMINIT,JDINIT,DTA0,&
MAXW,NW,AMPLW,FREQW,FAZEW,BODYW,CHARN,CUNIT,OUTALL,IUN4,IUN14,LP,AW,KODSM,DEGREE,rspi,gspi,common_files_path)
SELECT CASE (KODSM)
CASE(2:6)
   WRITE (MOUT,"(/' '/)")
CASE DEFAULT
   WRITE (MOUT,"(/' Constant term (Mo+So) =',F9.3/)") AMPLW(1) + AMPLW(2)
END SELECT
REWIND MGRW
DO  WHILE (LINE(1:4).NE.'C***'.AND.LINE(1:4).NE.'С***')   ! lat/rus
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
!*      SPI=(SIROTA*DVAPI)/360.d0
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
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN   ! ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN      !  ПРОВЕРЕНО
                  AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*dcos(SPI)*& !
                  &dcos(SPI)*1000.d0                                 !
               ENDIF                                              !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN           !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !ПРОВЕРЕНО
                  AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*dsin(2.d0*SPI)*1000.d0     !
               ENDIF                                                      !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !ПРОВЕРЕНО
                  AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*2*dcos(SPI)*1000.d0 !
               ENDIF                                                   !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN     !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !ПРОВЕРЕНО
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
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !ПРОВЕРЕНО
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
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !ПРОВЕРЕНО
                  AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*dsin(2.d0*SPI)*&
                  &1000000000.d0
               ENDIF                                                      !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !ПРОВЕРЕНО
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
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !ПРОВЕРЕНО
                  AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*2*dcos(SPI)*&
                  &1000000000.d0
               ENDIF                                                   !
               IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !ПРОВЕРЕНО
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
               IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !ПРОВЕРЕНО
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
               IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
WRITE (MOUT,"(A12,3X,3F10.3)")  PUNKT,R1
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
DO
   JJ = JJ + 1
   IF (JJ > NRES)  EXIT
   TIM = TIM + STEP
   CALL TIMCH (TIM,CHARN,CMOM,DENMES)
   IF (CMOM(1:9) > YYYYMMDD) CALL UTC2TDT (CMOM(1:9),DTA,YYYYMMDD,MUTC,LP, common_files_path)
! строго по Венцелю (поправку DTA смотреть только в начале блока) надо было бы:
!       IF (jj.eq.1)  call etmutc (jd,dta,tjmutc,outall,lp)
! и в этом случае для Турина с 1990 0101 к концу таблицы поправок (1999 0101),
! т.е. за 9 лет, набегает расхождение с PREDICT в силе тяжести
! примерно 0.05 мкГал.
   CALL CMOMJDAY (CMOM,JD,LP)
   TM = (JD - JDINIT + (DTA-DTA0)/86400.d0) *DVAPI
!                сут       секунды ---> сут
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
      IF (OCNOUT.EQ.'Y') THEN
!          WRITE (MOUT,"(A15,3(1X,F9.3))")  CMOM,TIDE,TIDEBODY,TIDEOCN
         WRITE (MOUT,"(A15,3(1X,F9.3))")  CMOM,TIDE,TIDE1,TIDEOCN
      ELSE
         WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE
      END IF
   ELSE
!*      SPI=(SIROTA*DVAPI)/360.d0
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
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN   ! ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN      !  ПРОВЕРЕНО
                     TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*dcos(SPI)*& !
                     &dcos(SPI)*dcos(DC)                                 !
                  ENDIF                                              !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN           !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !ПРОВЕРЕНО
                     TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*dsin(2.d0*SPI)*&    !
                     &dcos(DC)                                                   !
                  ENDIF                                                      !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !ПРОВЕРЕНО
                     TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*2*dcos(SPI)*dsin(DC) !
                  ENDIF                                                   !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN     !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !ПРОВЕРЕНО
                     TIDEGRS=TIDEGRS-D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(2.d0*SPI)*&    !
                     &dcos(DC)                                                   !
                  ENDIF                                                      !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !ПРОВЕРЕНО
                     TIDEGRS=TIDEGRS-D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*2*dcos(SPI)*&
                     &dsin(DC) !
                  ENDIF                                                   !
                  IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !ПРОВЕРЕНО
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
                  IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !ПРОВЕРЕНО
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
      IF (OCNOUT.EQ.'Y') THEN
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
END PROGRAM PROLET