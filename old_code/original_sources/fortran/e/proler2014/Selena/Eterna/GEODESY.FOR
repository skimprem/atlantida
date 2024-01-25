      SUBROUTINE GEODESY (DLAT,DLON,HEIGHT,IC,AZ,
*     ==================  --------------------->
     1                    COL,SIL,SISIL,PSI,COP,SIP,SISIP,SICOP,COCOP,
*                         <------------------------------------------
     2      GRAV,DUDSON,DR0,GCRADIUS,OUTALL,LP,rspi,gspi)
*                         ---> <------------------ -------->
*     DLAT - Ellipsoidal latitude, degrees
*     DLON - Ellipsoidal (=Geocentric) longitude, degrees
*   HEIGHT - Altitude, m
*   OUTALL =.TRU. to output information into LP
* At return:
* COL, SIL - Cosine, Sine of the geodetic latitude
*    SISIL = SIL*SIL
*      PSI - Geocentric latitude, rad.
* COP, SIP - Cosine, Sine of the geocentric latitude,
* SISIP=SIP*SIP,    SICOP=SIP*COP,    COCOP=COP*COP
*     GRAV - Gravity, m/s**2
*   DUDSON - DOODSON's constant, m**2/s**2:
*      DR0 - see below
* GCRADIUS - Geocentric radius, m

      Implicit none
      INTEGER*4   IC, LP
      REAL*8      DLAT, DLON, GRAV, AZ, EXCTR, DUDSON, GCRADIUS,
     1            FLATT, COL, SIL, SISIL,
     2            PSI, DR0, Q, QQ, COP, SIP, COCOP, SICOP, SISIP,
     3            RADIAN/57.295779513082320d0/,
     4            SECRAD/4.848136811095360d-6/
      REAL*4      HEIGHT
*     INTEGER*2   IPRINT/1/
      LOGICAL*4   OUTALL
* Parameters of Geodetic Reference System 1980:
      REAL*8 GEORAD/6378136.6d0/,    ! major semi axis, m
*            GEORAD/6378136.d0/,     !    from ETERNA 3.3
*            GEORAD/6378140.d0/,     ! In CONSTS.for ---> MARI.exe  (2008, July)
     1       ALFA /298.25642d0/,     ! IERS 2003 Technical Notes
*    1       EXCTR/6.6943800229d-3/, ! square of first excentricity
*    1       EXCTR/6.6944000000d-3/, !    from ETERNA 3.3
*    1       EXCTR/6.6943797861d-3   ! (298.257222d0) In CONSTS.for
     2 DEGM /3.986004418d14/,  ! geocentric gravit. constant, mm*3/s**2 (CONSTS)
*                  3.986004418d14 m**3/s**2  from IERS-92
     4 rspi,gspi,
* Astronomical parameters I.A.U. 1984
     5      PARLAX/3422.448d0/,     ! Moon parallax            CONSTS: the same)
     6      DMU/0.0123000383/       ! Mass Ratio Moon/Earth    CONSTS: the same)

      FLATT =  1.d0 / ALFA
      EXCTR = (2.d0 - FLATT) *FLATT  ! 0.006694380025

      SIL   = DLAT/RADIAN
      COL   = dcos(SIL)
      SIL   = dsin(SIL)
      SISIL = SIL*SIL

* Normal gravity, m/s**2
      Q = dsqrt(1.d0-EXCTR*SISIL)
      IF (GRAV.LT.9.5d0)  GRAV = 9.78032677d0
     1     * (1.d0 + 0.00193185138639d0*SISIL) / Q - HEIGHT*0.3086d-5
*      978 032.677*(1 + 0.0052790414 sinsir**2 + 0.0000232718 sinsir**4 +
*                      + 0.0000001262 sinsir**6 + 0.0000000007sinsir**8 )

* Ellipsoidal curvature radius Q, m
      Q  = GEORAD/ Q    ! (=Ellipsoidal curvature radius)
      QQ = Q*(1.d0-EXCTR) + HEIGHT

* Geocentric latitude PSI, rad.
      PSI = datan((QQ*SIL) / ((Q+HEIGHT)*COL))

* Geocentric radius GCRADIUS, m
**      GCRADIUS = dsqrt(((Q+HEIGHT)*COL)**2 + QQ*QQ*SISIL)
      GCRADIUS=rspi
* DOODSON's constant, m**2/s**2:
      DR0 = GEORAD * (1.d0 -
     1  (((55.d0/1296.d0*EXCTR + 5.d0/72.d0)*EXCTR + 1.d0/6.d0)*EXCTR))
      DUDSON = DR0*DR0 * 0.75d0*DEGM*DMU * (PARLAX*SECRAD/GEORAD)**3
      grav=0.d0
	grav=gspi
*     IF (OUTALL.AND.IPRINT.GT.0) THEN
      IF (OUTALL) THEN
        WRITE (LP,66)  GEORAD,ALFA,FLATT,EXCTR,DEGM
   66   FORMAT(/
     1  8X,'GEODETIC PARAMETERS (Geodetic Reference System 1980)'/
     2  ' Major semi axis',        F35.1,'  m'/
     3  ' Flattening           1/',F12.8,' =',F15.9/
     4  6X,'(First excentricity)**2',F26.11/
     5  ' Geocentric gravitat. constant',-14PF21.7,' e+14 m**3/s**2'/)
        WRITE (LP,106)  DLAT,PSI*RADIAN,DLON,HEIGHT,GRAV,GCRADIUS,IC,AZ
  106   FORMAT (/8X,'STATION PARAMETERS'/
     1  ' Latitude',                    F41.6,' deg'/
     2  ' Geocentric latitude',         F30.6,' deg'/
     3  ' Longitude',                   F40.6,' deg'/
     4  ' Height',                      F40.3,'    m'/
     5  ' Gravity',                     F42.6,' m/s**2'/
     6  ' Geocentric radius (+height)', F19.3,'    m'/
     7  ' Component of observations',   I17/
     8  ' Azimuth from north direction',F21.6,' deg')
        WRITE (LP,146)  PARLAX,DMU,DUDSON
  146   FORMAT (/8X,'ASTRONOMIC CONSTANTS (International. Astronomic',
     1  ' Union 1984)'/
     2  ' Moons mean sine parallax',F27.8/
     3  ' Mass relation Moon/Earth',F27.8/
     4  ' DOODSONs constant',       F34.8,' m**2/s**2'/) ! 2.627689 m**2/s**2
      END IF

* Functions of geocentric latitude:
      COP   = dcos(PSI)
      SIP   = dsin(PSI)
      SISIP = SIP*SIP
      SICOP = SIP*COP
      COCOP = COP*COP

      RETURN
      END
