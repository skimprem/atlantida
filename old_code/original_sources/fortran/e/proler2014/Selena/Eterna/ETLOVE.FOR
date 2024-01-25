      SUBROUTINE ETLOVE (DLAT,HEIGHT,OM0,OMR,GLAT,HLAT,KLAT,LLAT,TLAT,
*     =================  ----------> <-------------------------------
     1                   GRESON,HRESON,KRESON,LRESON,TRESON,OUTALL,LP)                   
*                        <--------------------------------- -------->
* The routine computes latitude dependent LOVE-numbers H and K,
* SHIDA-numbers DL, gravimeter factors DG and tilt factors DT
* using the WAHR-DEHANT-ZSCHAU model. Note: the latitude dependency is not
* given for all constituents in the WAHR-DEHANT-ZSCHAU model !!!!!!
* Reference:  DEHANT (1987), WAHR (1981), ZSCHAU and WANG (1987)

* The DIMENSION 12 is for the different degree and order constituents.

* Body tide amplitude factors for WAHR-DEHANT-ZSCHAU model.
* The NDFW resonance is approximated by
*    G(RES) = GLAT - GRESON*(DOM - OM0)/(OMR - DOM).
* Similar equations hold for the other parameters.

* Gravimetric amplitude factors, LOVE numbers h and k for degree 0...3 have
* been taken from DEHANT (1987), Table 7, 8 and 9 for an elliptical, uniformly
* rotating, oceanless Earth with liquid outer core and inelastic mantle
* (PREM Earth model with inelastic mantle from ZSCHAU) and for the 4th degree
* from DEHANT et. al (1989), Table 6). The resonance factors GRESON have been
* computed to fit the difference between body tide amplitude factors at O1 and
* PSI1 from DEHANT (1987), PREM model with elastic mantle (Table 1-3).
* The NDFW resonance frequency is 15.073729 deg./hour = 1.004915267 CPD UT,
* taken from WAHR (1981) because it is not given in DEHANT's papers.

* LP   - Printer unit
* IPRINT - Printout parameter (0 or 1) for the computed LOVE- and SHIDA-numbers
* DLAT   - Ellipsoidal latitude, deg
* HEIGHT   - Ellipsoidal height, m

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

      Implicit none
      INTEGER*4   LP,  I, L, M, IPRINT/0/            ! (0=NO, 1=YES)
      LOGICAL*4   OUTALL
      REAL*4      HEIGHT
      REAL*8      DLAT, COL, SIL, DN, PSI, THET, CT, CTCT, OM0, OMR,
     1            GLAT(12), LLAT(12), HLAT(12), KLAT(12), TLAT(12),
     2            GRESON,   LRESON,   HRESON,   KRESON,   TRESON,
     3            RADIAN/57.295779513082320d0/
* Parameters of Geodetic Reference System 1980:
      REAL*8 DEA/6378136.6d0/, DEE/0.006694398d0/
*                             ^ square of first excentricity

* The following values are concerning the elastic Earth model for the
* different degree and order constituents.
* LOVE numbers:
      REAL*8 G0(12), GP(12), GM(12), H0(12), HP(12),  HM(12),
     1       K0(12), KP(12), KM(12),
* SHIDA-numbers:
     2       DL0(12), DLP(12), DLM(12), DLATP(12), DLATM(12)

* LOVE numbers:
      DATA G0   /1.1576d0,  1.1542d0, 1.1600d0, 4*1.0728d0, 5*1.0363d0/
      DATA GP  /-0.0016d0, -0.0018d0,-0.0010d0,
     1           0.d0,      0.d0,     0.d0,    -0.0010d0,
     2           0.d0,      0.d0,     0.d0,     0.d0,    -0.000315d0/
      DATA GM   /0.0054d0,  11*0.d0/
      DATA H0   /0.6165d0,  0.6069d0, 0.6133d0, 4*0.2946d0, 5*0.1807d0/
      DATA HP   /0.0007d0,  0.0007d0, 0.0005d0,
     1           0.d0,      0.d0,     0.d0,     0.0003d0,
     2           0.d0,      0.d0,     0.d0,     0.d0,     0.00015d0/
      DATA HM   /0.0018d0,  11*0.d0/
      DATA K0   /0.3068d0,  0.3009d0, 0.3034d0, 4*0.0942d0, 5*0.0427d0/
      DATA KP   /0.0015d0,  0.0014d0, 0.0009d0, 
     1           0.d0,      0.d0,     0.d0,     0.0007d0,
     2           0.d0,      0.d0,     0.d0,     0.d0,     0.00066d0/
      DATA KM  /-0.0004d0,  11*0.d0/   
* SHIDA-numbers:
      DATA DL0  /0.0840d0, 0.0841d0, 0.0852d0,  4*0.0149d0, 5*0.0100d0/
      DATA DLP /-0.002D0, -0.002D0, -0.001D0,   9*0.d0/
      DATA DLM   /12*0.d0/
      DATA DLATP /12*0.d0/
      DATA DLATM /12*0.d0/

* Resonance frequency and resonance factors:
      OM0    = 13.943036D0
      OMR    = 15.073729D0
      GRESON = -0.000625d0
      HRESON = -0.002505d0
      KRESON = -0.001261d0
      LRESON =  0.0000781d0

* Cos and sin of ellipsoidal latitude
      SIL = DLAT/RADIAN
      COL = dcos(SIL)
      SIL = dsin(SIL)

* Ellipsoidal curvature radius DN, m
      DN = DEA/dsqrt(1.d0-DEE*SIL**2)

* Geocentric latitude PSI, deg.:
      PSI  = RADIAN * datan(((DN*(1.d0-DEE)+HEIGHT)*SIL) /
     1          ((DN+HEIGHT)*COL))
      THET = 90.d0-PSI
      CT   = dcos(THET/RADIAN)
      CTCT = CT*CT
      DLATP(1)  = 0.335410d0 * ((35.d0*CTCT-30.d0)*CTCT + 3.d0) /
     1           (3.d0*CTCT-1.d0)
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
        WRITE (LP,7001)  OM0,CT,OMR,CTCT,
     1                   GRESON,HRESON,KRESON,LRESON,TRESON
 7001   FORMAT(/
     1 ' Latitude dependent parameters for an elliptical, rotating,'/
     2 ' inelastic and oceanless Earth from WAHR-DEHANT-ZSCHAU model.'/
     3 '    frequency of wave O1:',F10.6,' deg/hour',F15.7,'cycle/day'/
     4 '    resonance frequency :',F10.6,' deg/hour',F15.7,'cycle/day'//
     5 '    resonance factor for G:',F10.6/
     6                  21X,'for h:',F10.6/
     7                  21X,'for k:',F10.6/
     8                  21X,'for l:',F10.6/
     9                  21X,'for T:',F10.6)
        WRITE (LP,7002)  DLAT
 7002   FORMAT
     1   (/4X,'ELASTIC FACTORS for ellipsoidal latitude',F9.4,' deg:'/
     2    17X,'Gravim.'/
     3    18X,'delta      LOVE      LOVE     SHlDA     Tilt'/
     4   '   degree  order    G         h         k         l        T')
        I = 0
        DO  L=2,4
          DO  M=0,L
            I = I + 1
            WRITE (LP,"(2I7,5F10.6)")
     1             L,M,GLAT(I),HLAT(I),KLAT(I),LLAT(I),TLAT(I)
          END DO
          WRITE (LP,*) ' '
        END DO
      END IF
      RETURN
      END
