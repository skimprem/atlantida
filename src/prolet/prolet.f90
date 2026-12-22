! PROLET: tidal prediction for a station from the wave groups and the ocean
! loading of PROLET.GRW (written by ATLANTIDA).
!
! Python (f2py, module mprolet):
!   mprolet.routines.prolet(filini, filnam, station_name, latitude, longitude,
!                           height, initim, dlit, step, ocnout, kod,
!                           grw_filename, common_files_path)
!   results: mprolet.inout.date_time (nres x 6) and mprolet.inout.prdata
!            (nres x 1, or nres x 3 = total, body, ocean when ocnout = 'Y')
! Files written to the current directory: RESULTS.DAT and RESULTS.PRN.
! `filini` is not used (kept for compatibility of the argument list).
module inout
   real(8), dimension(:,:), allocatable :: prdata
   integer(4), dimension(:, :), allocatable :: date_time
end module inout

module routines
   use prolet_text
   use prolet_time
   use eterna
   use wave_groups
   use prolet_errors, only: raise, failed, clear_error, error_code, error_message
   implicit none
   private
   public :: prolet, last_error
contains

subroutine last_error(code, message)
! Error of the last call of PROLET: code 0 - no error (see prolet_errors).
   integer(4), intent(out) :: code
   character(512), intent(out) :: message
   code = error_code
   message = error_message
end subroutine last_error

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
INTEGER(4), PARAMETER :: MAXW=1200

real(8) :: latitude, longitude
integer(4) :: initim(4)
integer(4) :: istep
integer(1) :: kod

REAL(8) :: AMPLW1(MAXW),AMPLW(MAXW),FAZEW(MAXW),FREQW(MAXW),&
BODYW(MAXW),AZIM=0.d0, GRAV, DC,FAZSM(MAXW),&
TIDEGR, TIDE, TIDEBODY, TIDEOCN,TIDEGRS,HSM(MAXW),&
TM, JDINIT, JD, D1,GE,FAZS,SPI,PTN,TIDE1,&
TIM0, DLIT, STEP, TIM, TIMSTA, TOUT,&
DVAPI=6.283185307179586476925d0

REAL(8), ALLOCATABLE, DIMENSION(:) :: AMPFACTOR,&                        ! Ngr
FAZSHIFT,FAZSHIFT1,&! Ngr
AMPOCN,&                           ! Nwocn
FAZOCN,&                            ! Nwocn
AMPFACTOROC,&
FAZSHIFTOC

REAL(4) :: HEIGHT, R1=1.0
REAL(8) :: DTA0,DTA, l_str, hh

INTEGER(2), allocatable, dimension(:) :: N1,   N2,&         ! Ngr
NUMROCN                          ! Nwocn

integer(2) :: NSTA, NFIN, IW

INTEGER(4) :: JG, NGR=1, IC=0, NRES, NW, NWOCN, JD45, JJ,&
IDUMMY4, IERR, L0=0,&
! Files:
MGRW=1, MOUT=3, LP=66, IUN4=4, IUN14=14, MUTC=8, LMIN1=-1

CHARACTER(5) :: CHEOF
INTEGER(4) :: numb
INTEGER(1) :: KODSM, DEGREE(MAXW)
CHARACTER(70) :: line
REAL(8) :: pi, rspi, gspi, condef
CHARACTER(1) ::   OCNOUT, CHARN, CHART
CHARACTER(4) ::   MODEL, BLANK4
CHARACTER(6), ALLOCATABLE, DIMENSION(:) :: NAMEGR,& ! Ngr
                                          NAMEWAV  ! Nwocn
CHARACTER(8) ::   DENMES, CUNIT
CHARACTER(9) ::   YYYYMMDD
CHARACTER(12) ::  station_name
CHARACTER(48) ::  FILNAM(4)
!                 FILNAM(1): name of PROLET.GRW for the protocol; 2..4 unused
CHARACTER(21) ::  CMOMINIT, CMOM
CHARACTER(30) ::  SAPKA
LOGICAL(4) ::    OUTALL, ERROR
character(1000) :: grw_filename, common_files_path
! filini: the parameter file PROLET.INI of the original, which read the
! parameters from it and saved them back; not used (kept in the argument list
! for compatibility).
character(1000) :: filini

CALL CLEAR_ERROR ()
CALL DELTA_T_NEW_RUN ()
! Variables with initial values in their declarations are static in Fortran:
! they are reset here so that repeated calls (from Python) behave like the
! first one.
NGR = 1
IC = 0
L0 = 0
NWOCN = 0
CHEOF='-EOF-'
LINE=' '
CHARN='N'
CHART='T'
MODEL='TAMU'
BLANK4=' '
CUNIT='nm/s**2'
SAPKA='Body+Ocean     BODY      Ocean'
OUTALL=.TRUE.
D1=2.63358352855
GE=9.79828685
CONDEF=42.140835
CALL BEGIN (FILNAM, station_name, latitude, longitude, HEIGHT, INITIM, DLIT, ISTEP,&
            OCNOUT, KOD, grw_filename, CMOMINIT, STEP, NRES, NGR, NWOCN, MGRW, MOUT, LP, KODSM)
IF (FAILED()) GOTO 900

SPI=(latitude*DVAPI)/360.d0
RSPI=6371000.D0*(1.D0+0.00335282*(0.333333333-SIN(SPI)*SIN(SPI)))
GSPI=9.79828685*(1.D0+0.0053024*SIN(SPI)*SIN(SPI))
ALLOCATE (AMPFACTOR(NGR),FAZSHIFT(NGR),N1(NGR),N2(NGR),&
FAZSHIFT1(NGR),AMPFACTOROC(NGR),FAZSHIFTOC(NGR),NAMEGR(NGR), STAT=IERR)
! IF (IERR.NE.0)  CALL STOPMEMO ()
IF (OCNOUT.NE.'Y') NWOCN = 0
! allocated also when empty: INLISP receives them in any case
ALLOCATE (AMPOCN(NWOCN), FAZOCN(NWOCN), NUMROCN(NWOCN),NAMEWAV(NWOCN), STAT=IERR)
CALL CHTIM (CMOMINIT,CHARN,ERROR,JD45,IDUMMY4,TIMSTA)
TIM0 = GETTIM0 (CHART,TIMSTA,L0,BLANK4)  ! TIM0 at New Year moment
CALL UTC2TDT (CMOMINIT(1:9),DTA0,YYYYMMDD,MUTC,LP, common_files_path)
IF (FAILED()) GOTO 900
DTA = DTA0
! JDINIT - Julian date for initial epoch
CALL CMOMJDAY (CMOMINIT,JDINIT)
! Tidal force development from tidal potential development
CALL ETPOTA (MODEL,latitude,longitude,HEIGHT,GRAV,AZIM,IC,CMOMINIT,JDINIT,DTA0,&
MAXW,NW,AMPLW,FREQW,FAZEW,BODYW,CHARN,CUNIT,OUTALL,IUN4,IUN14,LP,KODSM,DEGREE,rspi,gspi,common_files_path)
IF (FAILED()) GOTO 900
SELECT CASE (KODSM)
CASE(2:6)
   WRITE (MOUT,"(/' '/)")
CASE DEFAULT
   WRITE (MOUT,"(/' Constant term (Mo+So) =',F9.3/)") AMPLW(1) + AMPLW(2)
END SELECT
REWIND MGRW
DO  WHILE (LINE(1:4).NE.'C***')   ! lat/rus
   READ (MGRW,"(A4)",IOSTAT=IERR)  LINE
   IF (IERR.NE.0) THEN
      CALL STOPREAD (CHEOF,grw_filename,LMIN1)
      GOTO 900
   END IF
END DO
! The original wrote and re-read here seven scratch files (ssampl.txt,
! pr.txt, EX.TXT, waf.txt, deltaf.txt, amp.txt, sumampl.txt), but all its
! reading loops were "DO WHILE (IS_IOSTAT_END(unit))" with a unit number
! instead of an IOSTAT value, so they never ran (or, for components 7..9,
! crashed).  That code is removed.
!
! AMPLW1 is only used by MAINWAVE to pick the main wave of each group for
! the protocol RESULTS.PRN.  The original computed it from never initialised
! arrays (HS, FAZSM) for the components 2..9; the rigid-Earth amplitudes are
! used now.
IF (KODSM==7 .OR. KODSM==8 .OR. KODSM==9) THEN
   AMPLW1(1:NW) = CONDEF*AMPLW(1:NW)
ELSE IF (KODSM==0) THEN
   AMPLW1(1:NW) = AMPLW(1:NW)
ELSE
   AMPLW1(1:NW) = AMPLW(1:NW)*BODYW(1:NW)
END IF
CALL INLISP (grw_filename,NW,AMPLW1,FREQW,BODYW,FAZSM,&
NGR,NAMEGR,AMPFACTOR,FAZSHIFT,N1,N2,FAZSHIFT1,&
NWOCN,NAMEWAV,AMPOCN,FAZOCN,NUMROCN,&
CUNIT,MGRW,MOUT,LP,HSM,AMPFACTOROC,FAZSHIFTOC,KODSM)
IF (FAILED()) GOTO 900
IF (OCNOUT.EQ.'N')  WRITE (MOUT,"(/20X,'BODY')")
IF (OCNOUT.EQ.'Y')  WRITE (MOUT,"(/A45)")  SAPKA
WRITE (MOUT,"('C',44('*'))")
WRITE (MOUT,"(A12,3X,3F10.3)")  station_name,R1
WRITE (MOUT,"('77777777',12X,'0.000')")
WRITE (LP,85)  CMOMINIT,JDINIT,DTA0
85 FORMAT (/' START   ',A14/' JULIAN DATE',F15.4,' Correction to UTC',F9.2,' s'/)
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
   IF (CMOM(1:9) > YYYYMMDD) THEN
      CALL UTC2TDT (CMOM(1:9),DTA,YYYYMMDD,MUTC,LP, common_files_path)
      IF (FAILED()) GOTO 900
   END IF
! if strong to Wentzel (correction DTA see only at begin of block) it will be:
!       IF (jj.eq.1)  call etmutc (jd,dta,tjmutc,outall,lp)
! and this case for Turine from 1990 0101 to end of correction table (1999 0101),
! i.e. in 9 years accumulates difference with PREDICT at gravity approximate 0.05 uGal
   CALL CMOMJDAY (CMOM,JD)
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
         prdata(jj, 3) = tideocn
         WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE,TIDEBODY,TIDEOCN
      ELSE
         WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE
      END IF
   ENDIF
END DO
WRITE  (MOUT,"('99999999')")
WRITE  (MOUT,"('88888888')")
! Errors: the files are closed (an incomplete RESULTS.DAT is deleted, the
! protocol RESULTS.PRN is kept), the results are empty.
900 IF (FAILED()) THEN
   CLOSE (MOUT, STATUS='DELETE', IOSTAT=IERR)
   CLOSE (LP, IOSTAT=IERR)
   CLOSE (MGRW, IOSTAT=IERR)
   CLOSE (IUN4, IOSTAT=IERR)
   CLOSE (IUN14, IOSTAT=IERR)
   CLOSE (MUTC, IOSTAT=IERR)
   IF (allocated(prdata)) deallocate(prdata)
   IF (allocated(date_time)) deallocate(date_time)
   allocate(date_time(0, 6), prdata(0, 1))
   RETURN
END IF
ENDFILE(MOUT)
CLOSE  (MOUT)
ENDFILE(LP)
CLOSE  (LP)
CLOSE(MGRW)
DEALLOCATE (NAMEWAV, NUMROCN, FAZOCN, AMPOCN, STAT=IERR)
DEALLOCATE (NAMEGR, N2, N1, FAZSHIFT, AMPFACTOR, STAT=IERR)

end subroutine prolet

SUBROUTINE BEGIN (FILNAM, station_name, latitude, longitude, HEIGHT, INITIM, DLIT,&
                  ISTEP, OCNOUT, KOD, grw_filename, CMOMINIT, STEP, NRES, NGR, NWOCN,&
                  MGRW, MOUT, LP, KODSM)
! Checks the parameters, opens PROLET.GRW, RESULTS.DAT and RESULTS.PRN,
! writes the headers and reads the numbers of the wave groups and ocean waves.
!
! The original read the parameters from PROLET.INI, let the user edit them in
! a dialog (which replaced, for example, an invalid step by the nearest valid
! one and asked to confirm) and saved them back to the .INI file; it also
! made up output names (FILNAM(3), FILNAM(4)) that were not used.  The
! parameters are only checked now, and an invalid one is an error.
   IMPLICIT NONE
   INTEGER(1), INTENT(OUT)     :: KODSM
   INTEGER(4), INTENT(OUT)     :: NRES
   INTEGER(4), INTENT(IN)      :: MGRW, MOUT, LP
   INTEGER(4)                  :: NGR, NWOCN
   REAL(8)                     :: latitude, longitude, DLIT, STEP
   REAL(4)                     :: HEIGHT
   CHARACTER(*), INTENT(IN)    :: grw_filename
   CHARACTER(*), dimension(4)  :: FILNAM
   CHARACTER(*), INTENT(INOUT) :: station_name, CMOMINIT
   CHARACTER(*)                :: OCNOUT
   INTEGER(1)     :: KOD
   INTEGER(4)     :: INITIM(4), ITIM(4), ISTEP, KSTEP, IERR, M, L1 = 1, L70 = 70
   INTEGER(2), PARAMETER :: NECHO = 7
   CHARACTER(12)  :: DUR
   CHARACTER(70)  :: LINE, ECHO(NECHO)
   CHARACTER(16)  :: IDENT

   KODSM = KOD
   IF (INITIM(1) .LT. 100)  INITIM(1) = INITIM(1) + 2000 - INITIM(1) / 50 * 100
   ISTEP = INT(STEP)
   CALL CAPLET (L1, OCNOUT)
   ! the duration is used as written with F9.3, as the dialog of the original did
   WRITE (DUR, "(F9.3)", IOSTAT = IERR)  DLIT
   IF (IERR .EQ. 0)  READ (DUR, "(BN,F9.3)", IOSTAT = IERR)  DLIT
   IF (IERR .NE. 0) THEN
      CALL RAISE ('Invalid duration (days)')
      RETURN
   END IF
   INITIM = IABS(INITIM)
   DLIT   = DABS(DLIT)
   ISTEP  = IABS(ISTEP)
   IF (ISTEP .EQ. 0) THEN
      CALL RAISE ('Invalid STEP: 0 minutes')
      RETURN
   END IF
   KSTEP = ISTEP
   IF (KSTEP .GT. 1440) THEN
      KSTEP = KSTEP / 1440 * 1440
   ELSE
      DO WHILE (mod(1440, KSTEP) .NE. 0)
         KSTEP = KSTEP + 1
      END DO
   END IF
   IF (KSTEP .NE. ISTEP) THEN
      WRITE (LINE, "('Invalid STEP',I6,' min; the nearest valid step is',I6)") ISTEP, KSTEP
      CALL RAISE (trim(LINE)//' (a divisor or a multiple of 1440 minutes)')
      RETURN
   END IF
   IF (OCNOUT .NE. 'Y' .AND. OCNOUT .NE. 'N') THEN
      CALL RAISE ('Invalid OCEAN Tide output (ocnout): '//OCNOUT//'  Valid: Y, N')
      RETURN
   END IF

   ECHO = ' '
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
   END DO
   STEP = ISTEP * 60000.d0    ! msec
   WRITE (CMOMINIT, "(I4,2(1X,2I2.2))")  INITIM
   NRES = NINT(DLIT * 86400000.d0 / STEP) + 1

   OPEN (MGRW, FILE = grw_filename, status = 'old', action = 'read', IOSTAT = IERR)
   IF (IERR .NE. 0) THEN
      CALL RAISE ('Cannot open file '//trim(grw_filename), 2)
      RETURN
   END IF
   OPEN (MOUT, FILE = 'RESULTS.DAT', ACTION = 'WRITE', IOSTAT = IERR)
   IF (IERR .NE. 0) THEN
      CALL RAISE ('Cannot open file RESULTS.DAT for writing', 2)
      RETURN
   END IF
   IDENT = 'BODY Only'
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
   OPEN (LP, FILE = 'RESULTS.PRN', ACTION = 'WRITE', IOSTAT = IERR)
   IF (IERR .NE. 0) THEN
      CALL RAISE ('Cannot open file RESULTS.PRN for writing', 2)
      RETURN
   END IF
   WRITE (LP,"(A71)")   ECHO
   WRITE (LP,"(/' INPUT <--- Wave Groups: ',A49)")  FILNAM(1)
   WRITE (LP,"( 'OUTPUT ---> Tidal EFFECT: ',A/)")  'RESULTS.DAT'
   ISTEP = ISTEP * 60               ! sec
   STEP  = ISTEP * 1000.d0          ! millisec
   LINE = ' '
   CALL READGRWOPIS (grw_filename, NGR, LINE, MGRW, MOUT)
   IF (FAILED()) RETURN
   IF (OCNOUT .EQ. 'Y') CALL READGRWOPIS (grw_filename, NWOCN, LINE, MGRW, -MOUT)
   RETURN
END SUBROUTINE BEGIN

end module routines
