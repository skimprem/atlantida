      SUBROUTINE ECOF30 (DLAT,DLON,HEIGHT,GRAV,AZ,IC,GK,PK,
*     =================
     1                  OM0,OMR,G,H,K,L,T,
     2                  GRESON,HRESON,KRESON,LRESON,TRESON,
     3                  CUNIT,OUTALL,LP,rspi,gspi)
* Computes the geodetic coefficients for the tidal potential developments,
* DOODSON's normalization.
* Version 930706, modified 000812 by E.Boyarsky

* DLAT   - Latitude, deg.  |  Ellipsoidal values
* DLON   - Longitude, deg. |  in geodetic  reference
* HEIGHT - Height, m       |   system GRS80
* GRAV - Gravity (m/s**2). If GRAV < 9.50, it will be replaced by normal
*         gravity in the system above.
*   AZ - Azimuth, deg. (for tidal tilt only)
*   IC - Earth tide component to be computed (GC are geodetic coefficients):
*          -1  potential, GC in m**2/s**2
*           0  vertical acceleration, GC in nm/s**2,(positive down)
*           1  horizontal acceleration (tidal tilt) in azimuth AZ,GC in mas
*           2  vertical displacement, GC in mm
*           3  horizontal displacement in azim. AZ, GC in mm
*           4  vertical strain, GC in nstr
*           5  horizontal strain in azimuth AZ, geod. coeff., nstr
*           6  areal tidal strain, GC in nstr
*           7  shear tidal strain, GC in nstr
*           8  volume tidal strain, GC in nstr
*           9  ocean tides, GC in mm
* LP  - Formatted line printer unit
*     Output:
* GK - Geodetic coefficients  |   for degrees
* PK - Phases (deg.)          |   and orders:
*  (1)  2, 0         (4)  3, 0        (8)  4, 0
*  (2)  2, 1         (5)  3, 1        (9)  4, 1
*  (3)  2, 2         (6)  3, 2       (10)  4, 2
*                    (7)  3, 3       (11)  4, 3
*                                    (12)  4, 4
* OM0    - Frequency of O1, deg./hour
* OMR    - Frequency of the FCN eigenfrequency, deg./hour
* G      - Gravimetric factors at DLAT
* GRESON - Resonance factor for gravimetric factors
* H      - LOVE-numbers h at DLAT
* HRESON - Resonance factor for the LOVE-number h(2,1)
* K      - LOVE-numbers k at DLAT
* KRESON - Resonance factor for the LOVE-number k(2,1)
* L      - SHIDA-numbers l at DLAT
* LRESON - Resonance factor for the SHIDA-number l(2,1)
* T      - Tilt factors at DLAT
* TRESON - Resonance factor for tilt factor t(2,1)

* Called routine ETLOVE computes latitude dependent elastic parameters
* References: WILHELM and ZUERN (1984), ZUERN and WILHELM (1984)

      Implicit none
      CHARACTER*8 CUNIT
      INTEGER*4   LP, IC,  I
      REAL*8      DLAT, DLON, GRAV, GRAVGC, GRAV19, AZ, DUDSON, DF,
     1            GK(12), PK(12), GX(12), GY(12), GZ(12),
     2            COL, SIL, SISIL, PSI, GCRADIUS, DR0, DR10, Q, QQ,
     3            DC2, DC22, DC3, DC33, DC4, DC41, DC42, DC43,
     4            COA, SIA, COCOA, SISIA, SI2A, SICOA, DFAK, POISSON,
     5            COP, SIP, COCOP, SICOP, SISIP, TAP, TATAP,rspi,gspi,
     6            OM0, OMR, G(12), L(12), H(12), K(12), T(12),
     7            GRESON, LRESON, HRESON, KRESON, TRESON, PYTHAGOR,
     8            C01/1.11803398874989d0/,         ! dsqrt(5.d0) /2.d0
     9            C11/0.726184377413891d0/,        ! 3.d0 * dsqrt(15.d0) /16.d0
     A            C22/2.59807621135332d0/,         ! 3.d0 * dsqrt(3.d0)  / 2.d0
     B            RADIAN/57.295779513082320d0/,
     C            RADSEC/0.2062648062470963d0/
      REAL*4      HEIGHT
      LOGICAL*4   OUTALL,  GETAZIM/.FALSE./
      CHARACTER*3 NR(12)
      DATA        NR/'2,0', '2,1', '2,2', '3,0', '3,1', '3,2',
     1               '3,3', '4,0', '4,1', '4,2', '4,3', '4,4'/

      CALL GEODESY (DLAT,DLON,HEIGHT,IC,AZ,
*          -------- --------------------->
     1              COL,SIL,SISIL,PSI,COP,SIP,SISIP,SICOP,COCOP,
*                   <------------------------------------------
     2              GRAV,DUDSON,DR0,GCRADIUS,OUTALL,LP,rspi,gspi)
*                   ---> <------------------ -------->
* COL, SIL - Cosine, Sine of the geodetic latitude
*    SISIL = SIL*SIL
*      PSI - Geocentric latitude, rad.
* COP, SIP - Cosine, Sine of the geocentric latitude,
* SISIP=SIP*SIP,    SICOP=SIP*COP,    COCOP=COP*COP
*     GRAV - Gravity, m/s**2
*   DUDSON - DOODSON's constant, m**2/s**2:
*      DR0 - see in GEODESY
* GCRADIUS - Geocentric radius, m

      DR10   = GCRADIUS/DR0
      GRAVGC = GCRADIUS*GRAV    ! *m/s**2
      GRAV19 = GRAVGC * 1.d9    ! need only for IC=6
      DF     = RADSEC / GRAV    ! horiz. accelerat. ---> millisec of arc

* Geodetic coefficients for tidal potential, stored provisional in array GK:
      DC2    = DUDSON *DR10**2
      DC3    = DC2 *DR10
      DC4    = DC3 *DR10

      GK(1)  = DC2 *(0.5d0 - 1.5d0*SISIP)
      GK(2)  = DC2 *2.d0 *SICOP
      GK(3)  = DC2       *COCOP
      GK(4)  = DC3 *C01  *SIP *(3.d0 - 5.d0*SISIP)
      GK(5)  = DC3 *C11  *COP *(1.d0 - 5.d0*SISIP)
      GK(6)  = DC3 *C22  *SIP *COCOP
      GK(7)  = DC3 *COCOP*COP
      GK(8)  = DC4 *0.125d0 *((35.d0*SISIP - 30.d0)*SISIP + 3.d0)
      GK(9)  = DC4 *0.473473091d0 *SICOP *(6.d0 - 14.d0*SISIP)
      GK(10) = DC4 *0.777777778d0 *COCOP *(1.d0 -  7.d0*SISIP)
      GK(11) = DC4 *3.079201436d0*SICOP*COCOP
      GK(12) = DC4 *COCOP*COCOP

      PK = 0.d0  ! All together

* Geodetic coefficients for acceleration vector orientated to sperical
* coordinate system, in GX (north), GY (east), GZ (upwards), nm/s**2.
* Вычисление геодезических коэффициентов вектора приливных ускорений
* в сферической системе координат, сохраняемых в  DGX (север),
* DGY (восток), DGZ (по радиусу вниз), массив  nм/с**2.
      DC2    = DUDSON/DR0 *DR10 *1.d9
      DC22   = DC2 *2.d0
      DC3    = DC2 *DR10
      DC33   = DC3 *3.d0
      DC4    = DC3 *DR10
      DC41   = DC4 *0.473473091d0
      DC42   = DC4 *0.777777778d0
      DC43   = DC4 *3.079201436d0

      GX(1)  = -DC2  *3.d0  *SICOP
      GX(2)  =  DC22 *(COCOP-SISIP)
      GX(3)  = -DC22 *SICOP
      GX(4)  =  DC3  *C01   *COP *(3.d0 - 15.d0*SISIP)
      GX(5)  =  DC3  *C11   *SIP *(4.d0 - 15.d0*COCOP)
      GX(6)  =  DC3  *C22   *COP *(1.d0 -  3.d0*SISIP)
      GX(7)  = -DC33        *SIP*COCOP
      GX(8)  = -DC4  *SICOP *(7.5d0 - 17.5d0*SISIP)
*              in ETERNA21   0.125*(60.D0 + 140.D0*DSPSI**2)
*              Here in ETERNA30           - 140...
*                 ETERNA21(ETGCOF) was corrected by me too
      GX(9)  =  DC41 *((56.d0*SISIP - 54.d0)*SISIP + 6.d0)
      GX(10) = -DC42 *SICOP *(16.d0 - 28.d0*SISIP)
      GX(11) =  DC43 *COCOP *(4.d0*COCOP - 3.d0)
      GX(12) = -DC4  *4.d0  *COCOP *SICOP

      GY(1)  =  0.d0
      GY(2)  =  DC22 *SIP
      GY(3)  =  DC22 *COP
      GY(4)  =  0.d0
      GY(5)  =  DC3  *C11 *(1.d0 - 5.d0*SISIP)
      GY(6)  =  DC3  *C22 *2.d0 *SICOP
      GY(7)  =  DC33 *COCOP
      GY(8)  =  0.d0
      GY(9)  =  DC41 *SIP  *(6.d0 - 14.d0*SISIP)
      GY(10) =  DC42 *COP  *(2.d0 - 14.d0*SISIP)
      GY(11) =  DC43 *3.d0 *SIP*COCOP
      GY(12) =  DC4  *4.d0 *COP*COCOP

      GZ(1)  = DC2   * (1.d0 - 3.d0*SISIP)
      GZ(2)  = DC2   * 4.d0 *SICOP
      GZ(3)  = DC22  * COCOP
      GZ(4)  = DC33  * C01  *SIP *(3.d0 - 5.d0*SISIP)
      GZ(5)  = GY(5) * COP * 3.d0
      GZ(6)  = GY(6) * COP * 1.5d0
      GZ(7)  = GY(7) * COP
      GZ(8)  = DC4   * (1.5d0 - (15.d0 - 17.5d0*SISIP) * SISIP)
      GZ(9)  = GY(9) * COP * 4.d0
      GZ(10) = GY(10)* COP * 2.d0
      GZ(11) = GY(11)* COP * 4.d0/3.d0
      GZ(12) = GY(12)* COP

*      DGK(1) =DC2*0.5D0*(1.D0-3.D0*DSPSI**2)
*      DGK(2) =DC2*2.D0*DSPSI*DCPSI
*      DGK(3) =DC2*DCPSI**2
*      DGK(4) =DC3*1.118033989D0*DSPSI*(3.D0-5.D0*DSPSI**2)
*      DGK(5) =DC3*0.726184378D0*DCPSI*(1.D0-5.D0*DSPSI**2)
*      DGK(6) =DC3*2.598076212D0*DSPSI*DCPSI**2
*      DGK(7) =DC3*DCPSI**3
*      DGK(8) =DC4*0.125000000D0*(3.D0-30.D0*DSPSI**2+35.D0*DSPSI**4)
*      DGK(9) =DC4*0.473473091D0*2.D0*DSPSI*DCPSI*(3.D0-7.D0*DSPSI**2)
*      DGK(10)=DC4*0.777777778D0*DCPSI**2*(1.D0-7.D0*DSPSI**2)
*      DGK(11)=DC4*3.079201436D0*DSPSI*DCPSI**3
*      DGK(12)=DC4*DCPSI**4
* Geodetic coefficients for acceleration vector orientated to ellipsoidal
* coordinate system in GX (north), GY (east) and GZ (upwards), nm/s**2.
* Вычисление геодезических коэффициентов вектора приливных ускорений
* в эллипсоидальной системе координат, сохраняемых в  DGX (север),
* DGY (восток), DGZ (по радиусу вниз), массив  nм/с**2.
      Q   = SIL*COP - COL*SIP             ! sin(ellipsB - geocentrFI)
      COL = COL*COP + SIL*SIP             ! cos(ellipsB - geocentrFI)
      SIL = Q
      DO  I=1,12
        Q     = COL*GX(I) - SIL*GZ(I)
        GZ(I) = SIL*GX(I) + COL*GZ(I)     ! было у Венцеля
*       t(I)  = SIL*GX(I) + COL*GZ(I)
*       gz(i) = t(i)*2.d0 - gz(i)         ! удвоим коррекцию - будет как в MARI
        GX(I) = Q
      END DO

      Q   = (AZ+180.d0)/RADIAN
      COA = dcos(Q)
      SIA = dsin(Q)
      IF (IC.EQ.5.OR.IC.EQ.7) THEN        ! common for 2 cases
        SIA   = -SIA
        COA   = -COA
        COCOA = COA*COA
        SISIA = SIA*SIA
        SICOA = SIA*COA
        SI2A  = dsin(2.d0*Q)
        TAP   = dtan(PSI)
        TATAP = TAP*TAP
        DFAK  = 1.d9 / GRAVGC
      END IF

* Latitude dependent elastic parameters from WAHR-DEHANT-ZSCHAU model:
      CALL ETLOVE (DLAT,HEIGHT,OM0,OMR,G,H,K,L,T,
*          ------  ----------> <----------------
     1             GRESON,HRESON,KRESON,LRESON,TRESON,OUTALL,LP)
*                  <--------------------------------- -------->
      SELECT CASE (IC)
        CASE (-1)         ! Potential

        CASE (0)          ! Gravity
          GK = GZ
          PK = 180.d0

        CASE (1)          ! Tilt
          GETAZIM = .TRUE.
          DO  I=1,12
            Q  =  GX(I)*COA
            QQ = -GY(I)*SIA
            GK(I) = PYTHAGOR(Q,QQ) *DF
*                   --------
            IF (QQ.NE.0.d0.OR.Q.NE.0.d0)  PK(I) = datan2(QQ,Q) * RADIAN
          END DO

        CASE (2)          ! Смещение кверху
          DFAK = 1.d3/GRAV
          DO  I=1,12
            GK(I) = GK(I)*H(I)*DFAK
          END DO
          CALL NOTEST (LP)
*              ------
        CASE (3)          ! Смещение горизонтальное
          GETAZIM = .TRUE.
          DFAK = 1.d3*GCRADIUS/GRAV
          DO  I=1,12
            Q     = GX(I)*COA
            QQ    = GY(I)*SIA
            GK(I) = L(I) * PYTHAGOR(QQ,Q) *DFAK
*                          --------
            PK(I) = 0.d0
            IF (Q.NE.0.d0.OR.QQ.NE.0.d0)  PK(I) = datan2(QQ,Q)*RADIAN
          END DO
          CALL NOTEST (LP)
*              ------
          STOP '666'

        CASE (4)          ! Vertical Strain
* We use a spherical approximation for the vertical strain, i.e. eps(rr),
* and a Poisson ratio of 0.25 (see ZUERN and WILHELM 1984, p.282).
          POISSON = 0.25d0
          DFAK    = 1.d9*POISSON / (POISSON-1.d0)
          Q = 6.d0
          DO  I=1,12
            IF (I.EQ.4)  Q = 12.d0
            IF (I.EQ.8)  Q = 20.d0
            GK(I) = GK(I)*DFAK *(2.d0*H(I) - Q*L(I)) /GRAVGC
          END DO

        CASE (5)      ! Horisontal Strain
          GETAZIM = .TRUE.
* Real part is stored in GX, imaginary part is stored in GY. Formulas were
* given by Dr. W. Zuern, BFO Schiltach (personal communication) and tested
* against horizontal strain computed (with lower precision) by program ETIDEL.
* Results agreed to 0.3% and 0.1 degree for most of the waves,
* except for 2N2 and L2 (deviation of 3%).
*-----------------------------------------------------------------
!     DST2=COCOP            DCC2=COCOP-SISIP
!     DCT2=SISIP            DC2T=SISIP-COCOP
!     DCSTS=-SICOA          DCOTT =1/tan(TETA)  =TAP
!     DSAZ2=SI2A=2*SICOA    DCOTT2=1/tan(2*TETA)=-dtan(2*PSI)
* !OK -сверено с Венцелем-В.Б.Непоклоновым
*-----------------------------------------------------------------
              Q = 3.d0*SISIP - 1.d0
          GX(1) = (H(1) - L(1)*6.d0*(SISIP-COCOP)/Q)       *COCOA      !OK
     1          + (H(1) - L(1)*6.d0*SISIP/Q)               *SISIA      !OK
          GY(1) = 0.d0

              Q = -2.d0/dtan(2.d0*PSI)
          GX(2) = (H(2) - L(2)*4.d0)                       *COCOA      !OK
     1          + (H(2) + L(2)*(TAP*Q -1.d0/COCOP))        *SISIA      !OK
          GY(2) =       + L(2)*(Q-TAP)/COP                 *SI2A       !OK

          GX(3) = (H(3) + L(3)*2.d0*(TATAP-1.d0))          *COCOA      !OK
     1          + (H(3) + L(3)*(2.d0*TATAP-4.d0/COCOP))    *SISIA      !OK
          GY(3) =       - L(3)*2.d0*TAP/COP                *SI2A       !OK

              Q = 5.d0*SISIP - 3.d0
          GX(4) = (H(4) + L(4)*(33.d0-45.d0*SISIP)/Q)      *COCOA      !OK
     1           +(H(4) - L(4)* (1.d0+10.d0*SISIP /Q))     *SISIA      !OK
          GY(4) = 0.d0

              Q = 5.d0*SISIP - 1.d0
          GX(5) = (H(5) - L(5)*(1.d0+(40.d0*SISIP-10.d0)/Q))    *COCOA !OK
     1          + (H(5) + L(5)*(TATAP-1.d0/COCOP-10.d0*SISIP/Q))*SISIA !OK
          GY(5) =       + L(5)*10.d0*SIP /Q                     *SI2A  !OK

              Q = 2.d0*TATAP - 1.d0
          GX(6) = (H(6) + L(6)*(Q-6.d0))                   *COCOA      !OK
     1          + (H(6) + L(6)*(Q-4.d0/COCOP))             *SISIA      !OK
          GY(6) =         L(6)*2.d0*(TAP-1.d0/TAP)/COP     *SI2A       !OK

*             Q то же самое
          GX(7) = (H(7) + L(7)*3.d0*Q)                     *COCOA      !OK
     1          + (H(7) + L(7)*(3.d0*TATAP-9.d0/COCOP))    *SISIA      !OK
          GY(7) =       - L(7)*6.d0*TAP /COP               *SI2A       !OK

              Q = (60.d0*SISIP-12.d0) /((35.d0*SISIP-30.d0)*SISIP+3.d0)
          GX(8) = (H(8) - L(8)*(16.d0 - Q))                *COCOA      !OK
     1          + (H(8) - L(8)* (4.d0 + Q))                *SISIA      !OK
          GY(8) = 0.d0

              Q =  6.d0 /(7.d0*SISIP - 3.d0)
          GX(9) = (H(9) - L(9) *(16.d0 - Q))               *COCOA      !OK
     1          + (H(9) - L(9) * (4.d0 + Q))               *SISIA      !OK
          GY(9) =         L(9) /SIP*(3.d0 + Q)             *SI2A       !OK

              Q = 12.d0*SISIP /((7.d0*SISIP - 8.d0)*SISIP + 1.d0)
          GX(10) = (H(10) - L(10) *(16.d0 + Q))            *COCOA      !OK
     1           + (H(10) - L(10) * (4.d0 - Q))            *SISIA      !OK
          GY(10) =        - L(10) *SIP /COCOP
     1           *(6.d0 - 24.d0 /(7.d0*SISIP-1.d0))        *SI2A       !OK

               Q = 6.d0/COCOP
          GX(11) = (H(11) - L(11)*(16.d0 - Q))             *COCOA      !OK
     1           + (H(11) - L(11)* (4.d0 + Q))             *SISIA      !OK
          GY(11) =          L(11) /SIP*(9.d0 - Q)          *SI2A       !OK

               Q = Q*2.d0
          GX(12) = (H(12) - L(12)*(16.d0 - Q))             *COCOA      !OK
     1           + (H(12) - L(12)* (4.d0 + Q))             *SISIA      !OK
          GY(12) =          L(12)*SIP*Q                    *SI2A       !OK

          DFAK=1.d9/GCRADIUS/GRAV
          DO  I=1,12
            GK(I) = GK(I) * PYTHAGOR(GX(I),GY(I)) *DFAK
*                           --------
            PK(I) = PK(I) + datan2(GY(I),GX(I)) *RADIAN
          END DO

        CASE (6)          ! Areal strain
* We use a spherical approximation for the areal strain,
* i.e. eps(t,t) + eps(l,l), (see ZUERN and WILHELM 1984, p. 282).
          Q = 6.d0
          DO  I=1,12
            IF (I.EQ.4)  Q = 12.d0
            IF (I.EQ.8)  Q = 20.d0
            GK(I) = GK(I)*(2.d0*H(I) - Q*L(I)) / GRAV19
          END DO

        CASE (7)          ! Приливное напряжение сдвига земной деформации поверхности, nstr
          GY(1)  =   0.d0
          GY(2)  = L(2) * (dtan(2.d0*PSI) - TAP) /COP
          GY(3)  =-L(3) * 2.d0 *TAP  /COP
          GY(4)  =   0.d0
          GY(5)  = L(5) /(50.d0*SISIP-10.d0)  *SIP
          GY(6)  = L(6) * 2.d0 *(TAP-1.d0/TAP)/COP
          GY(7)  =-L(7) * 6.d0 * TAP          /COP
          GY(8)  =   0.d0
          GY(9)  = L(9) *(3.d0+ 6.d0/(7.d0*SISIP-3.d0))/SIP
          GY(10) =-L(10)*(6.d0-24.d0/(7.d0*SISIP-1.d0))*SIP /COCOP
          GY(11) = L(11)*(9.d0- 6.d0/COCOP)            /SIP
          GY(12) = L(12)*12.d0                         *SIP /COCOP

          DFAK=1.d9/GCRADIUS/GRAV*SI2A
          DO  I=1,12
            GK(I) = GK(I)*GY(I)*DFAK
          END DO
          CALL NOTEST (LP)
*              ------
        CASE (8)          ! Volume strain
* We use a spherical approximation, i.e. eps(t,t)+eps(l,l).
* Полное напряжение деформируемой поверхности Земли в 10**-9= nstr
          POISSON = 0.25d0
          DFAK = 1.d9*(1.d0 - 2.d0*POISSON)/(1.d0 - POISSON)
          Q = 6.d0
          DO  I=1,12
            IF (I.EQ.4)  Q = 12.d0
            IF (I.EQ.8)  Q = 20.d0
            GK(I) = GK(I)*DFAK*(2.d0*H(I) - Q*L(I)) / GRAVGC
          END DO

        CASE (9)          ! Океанский прилив
*         GK = GK/GRAV
          GK = 1.d0       ! uGal по амплитуде и фазе
      END SELECT

* Common loop for all components.
* For negative geodetic coefficients, use positive value and +180 deg to the phase.
      DO  I=1,12
        IF (GK(I).LT.0.d0) THEN
          GK(I) = -GK(I)
          PK(I) =  PK(I) + 180.d0
          IF (PK(I).LT.0.d0)  PK(I) = PK(I) + 360.d0
         END IF
      END DO

* Print geodetic coefficients:
      IF (OUTALL) THEN
        WRITE (LP,
     1    "(8X,'GEODETIC COEFFICIENTS AND PHASES FOR COMPONENT',I3)") IC
        IF (GETAZIM)  WRITE (LP,"(9X,'in AZIMUTH',F9.4,' Deg.')")  AZ
        WRITE (LP,"(' GC',A4,F14.5,A9,F16.6,' Deg.'/
     1         (' GC',A4,F14.5,A9,F16.6))")
     2         NR(1),GK(1),CUNIT,PK(1),(NR(I),GK(I),' ',PK(I),I=2,12)
      END IF
      RETURN
      END

      SUBROUTINE NOTEST (LP)
*     =================
      USE MSFLIB
      INTEGER*4    LP,  IDUMMY4
      CHARACTER*40 LINE/'This component has never been tested !!!'/

      WRITE (LP,"(' *** ',A40)")  LINE
      IDUMMY4 = messageboxqq (LINE//' 'C, ' 'C,
     1          MB$OKCANCEL.OR.MB$DEFBUTTON2.OR.MB$ICONQUESTION)
      IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
      RETURN
      END
