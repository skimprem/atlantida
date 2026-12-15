! PROLET: tidal potential and Earth model routines taken from ETERNA
! (H.-G. Wenzel): tidal force development, astronomical elements, Love
! numbers, geodetic coefficients.  Kept as in the original mprolet.f90 except
! that no scratch file is written and WAVE-B.LST is never created in the
! data directory.
module eterna
   use prolet_errors
   use prolet_text
   use prolet_time
   implicit none
contains

SUBROUTINE ETPOTA (MODEL,DLAT,DLON,HEIGHT,GRAV,AZ,&
IC,CMOMINIT,JDINIT,DTA,NWAV,IW,AMPLW,FREQW,FAZEW,BODYW,PRWAVE,CUNIT,&
OUTALL,IUN4,IUN14,LP,KODSM,DEGREE,rspi,gspi,common_files_path)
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
   INTEGER(4) :: IC, NWAV, IW, IUN4, LP, IUN14,  IERR, LMIN1=-1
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
   IF (FAILED()) RETURN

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
   IF (FAILED()) RETURN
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
         IF (IERR.GT.0) THEN
            CALL STOPREAD (CHERR,FILBIN,LMIN1)
            EXIT
         END IF
!                              --------
      ELSE
         READ(IUN4,"(5X,2I4,10I2,3F7.5,A5,F7.5,F8.6,F9.6)",IOSTAT=IERR)&
         &NRT,NRC,K,NS,NP,HH,NAMEW,DHD,DHT,DHTD


         IF (IERR.EQ.-1) EXIT
         IF (IERR.GT.0) THEN
            CALL STOPREAD (CHERR,FILFRM,LMIN1)
            EXIT
         END IF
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
      IF (IW >= NWAV) THEN
         CALL RAISE ('Too many waves in the tidal potential development', 3)
         EXIT
      END IF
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


   END DO

   IF (PRWAVE.EQ.'Y') THEN
      WRITE (LP,"(/' Number of waves',I6/)")  IW
      WRITE (*, "(/' Number of waves',I6/)")  IW
   END IF

   CLOSE (IUN4)
   CLOSE (IUN14)
!     -----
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
   integer(2) :: j                              !

   character(*), intent(in) :: formatted_wave_filename, binary_wave_filename 
   character(1) :: prwave
   character(80) :: line
   logical(4) :: exis14, exis4

   integer(4) :: ios
   nw = 0
   inquire(file = binary_wave_filename, exist = exis14)
   if (exis14) then
      open(unit = iun14, file = binary_wave_filename, form = 'unformatted', status = 'old', &
           action = 'read', iostat = ios)
      if (ios /= 0) then
         call raise('Cannot open file '//trim(binary_wave_filename), 2)
         return
      end if
      read (iun14, iostat = ios) line
      do  j = 1, 1000              ! re-writing comments till 'C****'
         if (ios /= 0) exit
         read(iun14, iostat = ios)  line
         if (ios /= 0) exit
         if (prwave .eq. 'Y')  write (lp,"(a81)")  line
         if (line(:5) .eq. 'C****') exit
      end do
      if (ios == 0) read (iun14, iostat = ios)  nw
      if (ios /= 0) call stopread('ERROR', binary_wave_filename, -1)
   else
      inquire(file = formatted_wave_filename, exist = exis4)
      if (.not. exis4) then
         call raise('File '//trim(formatted_wave_filename)//' not found', 2)
         return
      end if
      open(unit = iun4, file = formatted_wave_filename, status = 'old', action = 'read', &
           iostat = ios)
      if (ios /= 0) then
         call raise('Cannot open file '//trim(formatted_wave_filename), 2)
         return
      end if
      read (iun4, "(a80)", iostat = ios) line
      do  j = 1, 1000              ! comments till 'C****'
         if (ios /= 0) exit
         read(iun4,'(a80)', iostat = ios)  line
         if (ios /= 0) exit
         if (prwave .eq. 'Y')  write (lp,"(a81)")  line
         if (line(:5) .eq. 'C****') exit
      end do
      if (ios == 0) read  (iun4,"(i5)", iostat = ios) nw
      if (ios /= 0) call stopread('ERROR', formatted_wave_filename, -1)
   end if
   if (failed()) then
      close(iun4)
      close(iun14)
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
   GRESON, LRESON, HRESON, KRESON, TRESON, & !, PYTHAGOR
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
      CALL RAISE ('Horizontal displacement in azimuth (ETERNA component 3) is not implemented', 4)
      RETURN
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

end module eterna
