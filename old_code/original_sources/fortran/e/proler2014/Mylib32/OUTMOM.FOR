      CHARACTER*15 FUNCTION OUTMOM (MOMENT,IGOD)
*                  ===============
*  MOMENT (INTEGER, SEC SINCE YEAR BEGINNING)  ---->  STRING
*  OUTMOM (' DD/MM HH:MM:SS')

*  ':SS'  ARE    BLANK IF NUMBER OF SECONDS IS ZERO.
*  ALL STRING IS BLANK IF MOMENT=0

      Implicit none
      CHARACTER*21 CMOM
      LOGICAL*4    ERROR
      INTEGER*4    MOMENT, IGOD, ISEC
      INTEGER*2    KASIAN, M, NSUT, MES, NH, KDGOD(0:1), KDM(12,0:1)
      SAVE  KDGOD, KDM
      DATA  KDGOD/365, 366/,
     1      KDM/-1, 30, 58, 89, 119, 150, 180, 211, 242, 272, 303, 333,
     2          -1, 30, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334/

      IF (MOMENT.GE.0) THEN
        NSUT  = MOMENT/86400
        ISEC  = MOMENT - NSUT*86400
*        IF (NSUT.GT.1460)  STOP 'OUTMOM: Debug trap'

*       DO  M=IGOD,IGOD+3
        DO  M=IGOD,IGOD+27
          KASIAN = mod(M+3,4)/3
          IF (NSUT.GE.KDGOD(KASIAN)) THEN
            NSUT = NSUT - KDGOD(KASIAN)
          ELSE
            EXIT
          END IF
        END DO

        DO  MES=12,1,-1
          IF (NSUT.GT.KDM(MES,KASIAN))  EXIT
        END DO

        NSUT = NSUT - KDM(MES,KASIAN)
        NH   = ISEC/3600
        ISEC = ISEC - NH*3600
        M    = ISEC/60
        ISEC = ISEC - M*60

        WRITE (OUTMOM,    "(1X,I2.2,'/',I2.2)")  NSUT,MES
        WRITE (OUTMOM(7:),"(1X,I2.2,':',I2.2)")  NH,M
        IF (ISEC.GT.0)  WRITE (OUTMOM(13:),"(':',I2.2)") ISEC
      ELSE
        WRITE (CMOM,"('OUTMOM:',I12)")  MOMENT
        CALL ERRMOMENT (CMOM,ERROR)
*            ---------
        OUTMOM = ' '
      END IF

      RETURN
      END
