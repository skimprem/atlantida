      SUBROUTINE ETASTE (MODEL,DLON,CMOMINIT,DAS,DASP,DTUJD,DTA,
*     =================
     1                   OUTALL,LP)
* Version 910101  (CREATION 880130 BY H.-G.WENZEL)

* ASTRONOMICAL ELEMENTS FOR A SPECIFIC EPOCH GIVEN IN UTC

* Reference:
*   Wenzel, H.-G. 1976. Zur Genauigkeit von gravimetrischen
*   Erdegezeitenbeobachtungen. Wissenschaftliche Arbeiten der Lehrstuehle
*   fuer Geodaesie, Photogrammetrie und Kartographie an der technischen
*   Universitaet Hannover Nr. 67, Hannover 1976

*  MODEL - Tidal Potential Model:
*          'C'  - CTED   1973 tidal potential
*          'T'  - TAMURA 1987 tidal potential
*   DLON - Ellipsoidal Longitude of the Station, Deg.
* CMOMINIT - Start epoch (UTC)
*  DTUJD - Julian Date for Start Epoch
*    DTA - Difference TDT-UTC, s
*     LP - Output Unit

* Output:
* DAS(1...8), Deg.:
* DAS(1)  Tau Mean MOONTIME
* DAS(2)  S   Mean LONGITUDE of the MOON
* DAS(3)  H   Mean longitude of the SUN
* DAS(4)  P   Mean longitude of the PERIGEE of the MOON's orbit
* DAS(5)  N   Negative mean LONGITUDE of the ASCENDING NODE of the MOON
* DAS(6)  P1  Mean longitude of the PERIGEE of the SUN's orbit
* DAS(7)  JU  Period of JUPITER's opposition (Tamura 1987 development)
* DAS(8)  VE  Period of VENUS's  conjunction (ibid)

* DASP(1...8): Time derivatives of the corresponding variables DAS per HOUR

      Implicit none
      CHARACTER*21 CMOMINIT
      INTEGER*4    LP,  I
      REAL*8       DTA
      REAL*8       DLON, DAS(8), DASP(8), DTUJD,
     1             TH, TUT19, TUT20, DAL, DALP, CENT,
     2             DT19, DT20, DT2, DT3, DT40, DT29, DT59,
     3             DS, DSP, DH, DHP, DDS, DDSP, DDH, DDHP,
     4             DRAD/0.0174532925199433d0/
      CHARACTER*1  MODEL
      LOGICAL*4    OUTALL

* EPOCH TUT19 IN JULIAN CENTURIES REFERRING TO 1. JANUARY 1900
*       TUT20                               TO 1. JANUARY 2000 12h (полдень)
      TUT19 = (DTUJD-2415020.d0)/36525.d0
      TUT20 = TUT19 - 1.d0
      DT19  = TUT19 + DTA/3155760000.d0
      DT20  = DT19  - 1.d0

      READ (CMOMINIT(11:12),"(F2.0)")  TH
      IF (OUTALL)  WRITE (LP,01) CMOMINIT,DTUJD,DTA
   01 FORMAT (/
     1  ' ASTRONOMIC ELEMENTS FOR INITIAL EPOCH',A23,' UTC'/
     2  ' JULIAN DATE',F12.1,12X,'CORRECTION  UTC---->DT19',F9.2,' s')

      DT2  = DT19*DT19
      DT3  = DT2 *DT19
      CENT = 1.d0 / 876600.d0     ! 876600 = 24*36525

      IF (MODEL.EQ.'C') THEN    ! Melchior, p. 35
        IF (OUTALL)  WRITE (LP,03)
   03   FORMAT ('   BROWN''S FORMULAE FOR THE MOON'/
     1          ' NEWCOMB''S FORMULAE FOR THE SUN'/
     2          '  TAMURA''S FORMULAE FOR JUPITER AND VENUS')
* Ernest William Brown (November 29 1866 Ц July 22 1938 )
* Brown, E.W., 1919: Tables of the Motion of the Moon, 3 vol.,
* Yale University Press, New Haven, Connecticut, 151 pp.
* Named at the XIIIth GA of the IAU in 1967 and based on the ILE
* with the new (1964) system of astronomical constants and some corrections
* to terms in Brown's lunar theory. This version of the ILE was tabulated in
* the ephemerides from 1968 through 1971. Serious flaws in ET1 were evident
* by 1970.

        DAS(2) = 270.434164d0 + 481267.8831417d0*DT19 - 0.0011333d0*DT2
     1              + 0.0000019d0*DT3
        DAS(3) = 279.696678d0 +  36000.7689250d0*DT19 + 0.0003025d0*DT2
        DAS(4) = 334.329556d0 +   4069.0340333d0*DT19 - 0.010325d0*DT2
     1              - 0.0000125d0*DT3
        DAS(5) = 100.816725d0 +   1934.1420083d0*DT19 - 0.0020778d0*DT2
     1              - 0.0000022d0*DT3
        DAS(6) = 281.220833d0 +      1.719175d0*DT19  + 0.0004528d0*DT2
     1              + 0.0000033d0*DT3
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
        DAL  = 280.4606184d0 + 36000.7700536d0*TUT20 + 0.00038793d0*DT2
     1            - 0.0000000258d0*DT2*TUT20
        DALP = (36000.7700536d0 + 0.00038793d0*TUT20 * 2.d0
     1            - 3.d0*0.0000000258d0*DT2) * CENT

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
*                write (*,*)  'th  ',th
*                write (*,*)  'dal ',dal
*                write (*,*)  'ds  ',ds
*                write (*,*)  'dlon',dlon
        DAS(1) = DAL - DS + DLON + TH*15.d0
*                write (*,*)  'tau ',das(1)
*                write (*,*)  ' '
*                read (*,*)
        DAS(2) = DS + DDS
        DAS(3) = DH + DDH
        DAS(4) = 83.353243d0  + 4069.013711d0*DT20 - 0.010324d0*DT2
        DAS(5) = 234.955444d0 + 1934.136185d0*DT20 - 0.002076d0*DT2
        DAS(6) = 282.937348d0 +    1.719533d0*DT20 + 0.0004597d0*DT2

* SPEEDS, Deg./Hour
        DASP(1) = DALP - DSP + 15.d0
        DASP(2) = DSP + DDSP
        DASP(3) = DHP + DDHP
        DASP(4) = (4069.013711d0 - 0.0103240d0*DT40) * CENT
        DASP(5) = (1934.136185d0 - 0.0020760d0*DT40) * CENT
        DASP(6) =    (1.719533d0 + 0.0004597d0*DT40) * CENT
      END IF

* JUPITER'S AND VENUS'S arguments from Tamura's 1987 formulae for both models
      DAS(7)  = 248.1d0 + 32964.47d0*DT20
      DAS(8)  =  81.5d0 + 22518.44d0*DT20
      DASP(7) = 32964.47d0 * CENT
      DASP(8) = 22518.44d0 * CENT

      DO  I=1,8
        DAS(I) = dmod(DAS(I),360.d0)
        IF (DAS(I).LT.0.d0)  DAS(I) = DAS(I) + 360.d0
      END DO

      IF (OUTALL)  WRITE (LP,05) (DAS(I),DASP(I), I=1,8)
   05 FORMAT (' local Moontime        TAU',F20.11,' Deg. ',F18.11,
     1                                            ' Deg./Hour'/
     2        ' lunar longitude       S  ',F20.11,   6X,   F18.11/
     3        ' solar longitude       H  ',F20.11,   6X,   F18.11/
     4        ' lunar perigee longit. P  ',F20.11,   6X,   F18.11/
     5        ' lunar node longitude  N  ',F20.11,   6X,   F18.11/
     6        ' solar perigee longit. P1 ',F20.11,   6X,   F18.11/
     7        ' JUPITER opposition       ',F20.11,   6X,   F18.11/
     8        ' VENUS  conjunction       ',F20.11,   6X,   F18.11/)
*      Venus   longitude    (in ETERNA 3.3 output - F08)
*      Jupiter longitude    (in ETERNA 3.3 output - F10)
* in ETERNA 3.3:   F07 - Mercury, F09 - Mars, and F11- Saturn
* In ETERNA 3.0 Wenzel tells:
* DAS(7)  JU  Period of JUPITER's opposition (Tamura 1987 development)
* DAS(8)  VE  Period of VENUS'   conjunction (ibid)
* So, they are not longitudes, in version 3.0 !!!
* And they cannot be in degrees (though Wenzel writes "DEG." in their format!
      RETURN
      END
