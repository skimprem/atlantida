      SUBROUTINE ETPOTA (MODEL,DLAT,DLON,HEIGHT,GRAV,AZ,
*     =================  ----------------------------->
     1                   IC,CMOMINIT,JDINIT,DTA,
*                        --------------------->  
     2                   NWAV,IW,AMPLW,FREQW,FAZEW,BODYW,PRWAVE,CUNIT,
*                        ---> <------------------------- ----------->
     3                 OUTALL,IUN4,IUN14,LP,aw, KODSM,DEGREE,rspi,gspi)
*                        ------------------->
* The routine computes amplitudes, phases, frequencies and BODYW tide amplitude
* factors for a number of different Earth tide components using two
* different tidal potential developments.
* Version 930710, modified 000812 by E.Boyarsky

* Attention: This routine has finally not been tested for vertical
*            and horizontal displacements and for shear tidal strain !!!!

*  MODEL - Tidal potential development:
*           'C' - CARTWRIGHT-TAYLOR-EDDEN 1973, 505 WAVES
*           'T' - TAMURA 1987,                 1200 WAVES
*   DLAT - Ellipsoidal latitude, deg.)  |   in geodetic
*   DLON - Ellipsoidal longitude, deg.) |   reference
* HEIGHT - Ellipsoidal height, m        |   system GRS80
*   GRAV - GRAVITY IN m/s**2 (IF GRAV=0 IT IS REPLACED BY NORMAL GRAVITY)
*     AZ - AZIMUT, Deg. FROM NORTH DIRECTION (VALID ONLY FOR TIDAL TILT)
*     IC - Earth tide component to be computed:
*           -1  potential, m**2/s**2.
*            0  vertical acceleration, nm/s**2, (positive downward)
*            1  tilt in azimuth AZ, msec of arc
*            2  vertical displacement, mm
*            3  horizontal displacement in azim. AZ, mm
*            4  vertical strain, nstr
*            5  horizontal strain in azimuth AZ, nstr
*            6  areal tidal strain, nstr
*            7  shear tidal strain, nstr
*            8  volume tidal strain, nstr
*            9  ocean tides, mm
* CMOMINIT - Initial epoch, UTC
* JDINIT - Julian date for CMOMINIT
*    DTA - Reduction to ephemeris time TDT (Difference TDT-UTC), s
*   NWAV - Number of waves in the ordered tidal potential development
* PRWAVE = 'Y'  Tidal potential and tidal force development will be printed
*     LP - Output unit
*        Output:
*     IW - Number of defined tidal waves
*  AMPLW - Tidal amplitudes (mcGal, mseca...)
*  FAZEW - Tidal phases, radians at initial epoch
*  FREQW - Tidal frequencies, cycle/day
*  BODYW - BODYW tide amplitude factors
*         (then MAINWAVE sets: if RIGID='R' all BODYW=1.0, see also INLISTGRP).

* DAS(1...8), Deg.:
* DAS(1)  MEAN MOONTIME
* DAS(2)  Mean longitude of the Moon
* DAS(3)  Mean longitude of the Sun
* DAS(4)  Mean longitude of the perigee of the Moon's orbit
* DAS(5)  Negative mean longitude of the ascending node of it
* DAS(6)  Mean longitude of the perigee of the Sun's orbit
* DAS(7)  Period of Jupiter's opposition (Tamura 1987 development)
* DAS(8)  Period of Venus's conjunction  (Tamura 1987 development)
* DASP(1...8): Time derivatives of the corresponding variables DAS per hour

*   IUN4 - Formatted unit where the tidal potential development has to be
*          stored before the execution of ETPOTA (e.g. file etcpot)
*  IUN14 - Binary copy of file TAPE4.LST on file TAPE14.LST to save execution
*          time. ETPOTA opens the file with status 'OLD' if it exists,
*          Otherwise - with status 'NEW' and then TAPE4 will be copied on
*          TAPE14 during the execution of ETPOTA.
*     LP - OUTPUT UNIT

* Called routines:
*   - ETASTE computes astronomical elements
*   - ETGCOF computes geodetic coefficients
*        - ETLOVE computes latitude dependent elastic parameters
*   - OPEWAV opens file with wave list (Boyarsky)

      Implicit none
      LOGICAL*4    OUTALL, EXIS14/.TRUE./
      CHARACTER*48 FILFRM/'WAVE-F.LST'/, FILBIN/'WAVE-B.LST'/
      CHARACTER*5  CHERR/'ERROR'/
      CHARACTER*1  MODEL, PRWAVE
      CHARACTER*12 CMODEL
      CHARACTER*8  CUNIT
      CHARACTER*4  NAMEW
      INTEGER*2    K, NS(8), NP, J, JL, NRT, NRC
      INTEGER*4    IC, NWAV, IW, IUN4, LP, IUN14,  IERR, LMIN1/-1/,aw
      CHARACTER*21 CMOMINIT
* MY      REAL*8    PSI, DT ???
      REAL*4       HEIGHT
      REAL*8       DLAT, DLON, GRAV, AZ, JDINIT,rspi,gspi,
     1             AMPLW(NWAV), FREQW(NWAV), FAZEW(NWAV), BODYW(NWAV),
     2             DT, DT20, X(3), HH(3), HH4, DAS(8), DASP(8),
     3             GK(12), PK(12), DELTA(12), DELTAR,
     4             DHD, DHT, DHTD, C1, C2, C3,AMDHT, DTA,amdhd
	INTEGER*1      KODSM,DEGREE(NWAV) 
      REAL*8       OM0, OMR,
     1             GLAT(12), LLAT(12), HLAT(12), KLAT(12), TLAT(12),
     2             GRESON,   LRESON,   HRESON,   KRESON,   TRESON,
     3             DRAD/0.01745329251994330d0/

* Compute geodetic coefficients and BODYW tide amplitude factors for the
* WAHR-DEHANT-ZSCHAU model. The NDFW resonance is approximated by
*     G0 - GRESON*(DOM - OM0)/(OMR - DOM),
* similar equations hold for the other components.

* Gravimetric amplitude factors, LOVE numbers h and k for zero to third degree
* tidal potential have been taken from DEHANT 1987, table 7, 8 and 9 for
* elliptical, uniformly rotating, oceanless Earth with liquid outer core and
* inelastic mantle (PREM Earth model with inelastic mantle from ZSCHAU) and for
* the fourth degree from DEHANT et al. 1989, table 6). The resonance factors
* GRESON have been computed to fit the difference between BODYW tide amplitude
* factors at waves O1 and PSI1 from DEHANT 1987, PREM model with elastic mantle
* (table 1 - 3). The NDFW resonance frequency is 15.073729 degree per
* hour = 1.004915267 CPD UT, taken from WAHR 1981 (because it is not given in
* any of DEHANT's papers).
* OM0    - Frequency of O1, deg./hour
* OMR    - Frequency of the FCN eigenfrequency, deg./hour
* GLAT   - Gravimetric factors at DLAT
* GRESON - Resonance factor for gravimetric factors
* HLAT   - LOVE-numbers h at DLAT
* HRESON - Resonance factor for the LOVE-number h(2,1)
* KLAT   - LOVE-numbers k at DLAT
* KRESON - Resonance factor for the LOVE-number k(2,1)
* LLAT   - SHIDA-numbers l at DLAT
* LRESON - Resonance factor for the SHIDA-number l(2,1)
* TLAT   - Tilt factors at DLAT
* TRESON - Resonance factor for tilt factor t(2,1)

*          Dimension 12 is for degrees and orders: | ETERNA33 has too:
*  (1)  2, 0         (4)  3, 0        (8)  4, 0    | (13) - (18) for degree 5
*  (2)  2, 1         (5)  3, 1        (9)  4, 1    | (19) - (25) for degree 6
*  (3)  2, 2         (6)  3, 2       (10)  4, 2    |
*                    (7)  3, 3       (11)  4, 3    |
*                                    (12)  4, 4    |

*     Geodetic coefficients:
      CALL ECOF30 (DLAT,DLON,HEIGHT,GRAV,AZ,IC,GK,PK,
*          ------
     1             OM0,OMR,GLAT,HLAT,KLAT,LLAT,TLAT,
     2 GRESON,HRESON,KRESON,LRESON,TRESON,CUNIT,OUTALL,LP,rspi,gspi)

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
	
*	rewind aw
	open(aw,file='\ATLANTIDA31\WORK\sumampl.txt')
*     Astronomical elements for initial epoch:
      CALL ETASTE (MODEL,DLON,CMOMINIT,DAS,DASP,JDINIT,DTA,OUTALL,LP)
*          ------

*     Interpolation factors for CTED 1973 potential coefficients at
*     start epoch by linear least squares interpolation (see WENZEL 1976)
      DT20 = (JDINIT-2451544.d0) / 36525.d0
      DT   = (JDINIT-2415020.d0) / 36525.d0
      X(1) = 0.550376d0 - 1.173312d0*DT
      X(2) = 0.306592d0 + 0.144564d0*DT
      X(3) = 0.143033d0 + 1.028749d0*DT

* OPENING FILE WITH WAVE LIST (BINARY OR FORMATTED)

      CALL OPEWAV (IW,FILFRM,FILBIN,EXIS14,PRWAVE,IUN4,IUN14,LP)
*          ------
      IF (MODEL.EQ.'C')  CMODEL = ' CTED 1973'
      IF (MODEL.EQ.'T')  CMODEL = ' TAMURA 1987'
      IF (MODEL.EQ.'U')  CMODEL = " User's File"
      IF (PRWAVE.EQ.'Y')
     1         WRITE (LP,56)  CMODEL,FILFRM,CMOMINIT,IC,IW,CUNIT
   56 FORMAT (' TIDAL POTENTIAL FROM DEVELOPMENT -',A14,A49/
     1        ' INITIAL EPOCH',A23/
     2        ' COMPONENT',I6/ ' NUMBER OF WAVES',I6//
     3        '   NR.      ARGUM.Numbers  NP  H1870   H1924   H1960  ',
     4        '  H(T)    AMPL.   PHASE      FREQUENCY',40X,'FREQUENCY'/
     5        A63,9X,'[Deg]     [Deg./Hour]',38X,'[Cycle/Day]')

* TIDAL FORCE DEVELOPMENT FROM TIDAL POTENTIAL DEVELOPMENT
      IW   = 0
      
      DO  JL=1,1500
*     ~~~~~~~~~~~~~
*  NRC - CTED   1973 Wave Number
*  NRT - TAMURA 1987 Wave Number

        IF (EXIS14) THEN
          READ (IUN14,IOSTAT=IERR) NRT,NRC,K,NS,NP,HH,NAMEW,DHD,DHT,DHTD
	
	    IF (IERR.EQ.-1) EXIT
          IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILBIN,LMIN1)
*                              --------
        ELSE
          READ(IUN4,"(5X,2I4,10I2,3F7.5,A5,F7.5,F8.6,F9.6)",IOSTAT=IERR)
     1                             NRT,NRC,K,NS,NP,HH,NAMEW,DHD,DHT,DHTD
	    
		 
          IF (IERR.EQ.-1) EXIT
          IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILFRM,LMIN1)
*                              --------
* По Мельхиору (с.46)
*  аргумент = a*tau + b*s + c*h + d*p + e*N' + f*ps, где
* tau =NS(1) - среднее Лунное время
*  s  =NS(2) - средняя долгота Луны
*  h  =NS(3) - средняя долгота Солнца
*  p  =NS(4) - долгота перигея Луны
*  N' =NS(5) - долгота восходящего узла Луны с обратным знаком
*  ps =NS(6) - долгота перигея Солнца
*Тамура добавил еще два слагаемых:    + g*u + h*v
*  u  =NS(7) - для Юпитера
*  v  =NS(8) - для Венеры
*Ниже в таблице:
*    p   - степень потенциала
*    a ... h - Ааргументы 1 - 8
*    NP  - фазовое число (к фазе надо прибавить  NP*PI/2)
*COLUMN  28...29: ARGUMENT  7 (ONLY VALID FOR TAMURA 1987 POTENTIAL)
*COLUMN  30...31: ARGUMENT  8 (ONLY VALID FOR TAMURA 1987 POTENTIAL)
*COLUMN  32...33: PHASE NUMBER NP,  NP*PI/2 IS BE ADDED TO PHASE
*COLUMN  34     : BLANK
*COLUMN  35...40: CARTWRIGHT-TAYLER-EDDEN POTENTIAL AMPLITUDE FOR EPOCH 1870 HH(1)
*COLUMN  41     : BLANK
*COLUMN  42...47: CARTWRIGHT-TAYLER-EDDEN POTENTIAL AMPLITUDE FOR EPOCH 1924 HH(2)
*COLUMN  48     : BLANK
*COLUMN  49...54: CARTWRIGHT-TAYLER-EDDEN POTENTIAL AMPLITUDE FOR EPOCH 1960 HH(3)
*COLUMN  55     : BLANK
*COLUMN  56...59: DARWIN NAME OF THE WAVE
*COLUMN  60     : BLANK
*COLUMN  61...66: DOODSON POTENTIAL AMPLITUDE REFERRING TO EPOCH 1900        DHD
*COLUMN  67     : BLANK
*COLUMN  68...74: TAMURA  POTENTIAL AMPLITUDE REFERRING TO EPOCH 2000        DHT
*COLUMN  75     : BLANK
*COLUMN  76...83: TAMURA  TIME DERIVATIVE OF AMPLITUDE PER JULIAN CENTURY    DHTD
*COLUMN  84     : BLANK
*COLUMN  85...91: BUELLESFELD POTENTIAL AMPLITUDE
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

        IF ((NRC.EQ.0.AND.MODEL.NE.'T')
     1  .OR.(NRT.EQ.0.AND.MODEL.EQ.'T'))  CYCLE
*              (This wave is absent in given model)
        IW = IW + 1

*       HH4 is JL-th wave amplitude that is interpolated for epoch DT
        HH4 = HH(1)*X(1) + HH(2)*X(2) + HH(3)*X(3)
*       IF (MODEL.EQ.'D')  HH4 = DHD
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
**	IF (NAMEW=='M2') THEN
**	open(77, file='a.txt')
**	write(77,*) IW, KODSM,DEGREE(IW)
**	ENDIF
      IF (KODSM==2 .OR. KODSM==3 .OR. KODSM==4 .or. kodsm==5 .or.
     1	 kodsm==6 .or. kodsm==7 .or. kodsm==8 .or. kodsm==9) THEN
      AMPLW(IW)=AMDHT
	
	ELSE
        AMPLW(IW) = C1
	ENDIF
        FREQW(IW) = C3/15.d0          ! Cycle/day
        FAZEW(IW) = C2*DRAD           ! Radian
*       FREQW(IW) = C3*DRAD           ! Radian/Hour
*                 if (iw.eq.900) write (lp,*) 'EPOT fazew M2',c2
        IF (PRWAVE.EQ.'Y')  WRITE
     1     (LP,"(1X,2I4,10I2,4(1X,F7.5),1X,F8.4,1X,F9.4,1X,F12.8,A5,
     2           2(1X,F8.6),2(1X,F12.8))")
     3              NRT,NRC,K,NS,NP,HH,HH4,C1,C2,C3,NAMEW,
     4              DHD,DHT,DHTD,FREQW(IW)
	   write(aw,'(a5,4x,f12.8)') namew, c1
	   
	
      END DO
	write(aw,*) '***'
	 
      IF (PRWAVE.EQ.'Y') THEN
        WRITE (LP,"(/' Number of waves',I6/)")  IW
        WRITE (*, "(/' Number of waves',I6/)")  IW
      END IF
	
      CLOSE (IUN4)
      CLOSE (IUN14)
*     -----
      RETURN
      END
