      INTEGER*4 FUNCTION MESMOM (IDATE,IHMS,NOVMES,IGOD)
*               ===============
*  IDATE (DDMM) & IHMS (HHMMSS) ออออ> MOMENT IN SEC

      Implicit none
      INTEGER*4    IDATE, IHMS, NOVMES, IGOD
      CHARACTER*21 CMOM
      LOGICAL*4    ERROR
      INTEGER*2    IDEN, MES, M, KASIAN, KDM(12)
      SAVE         KDM
      DATA  KDM/-1, 30, 58, 89, 119, 150, 180, 211, 242, 272, 303, 333/

      IDEN = IDATE/100
      MES  = IDATE - IDEN*100

      IF (IDEN.LT.1.OR.IDEN.GT.31.OR.MES.LT.0.OR.MES.GT.12)  THEN
        WRITE (CMOM,"('DDMM=',I4)")  IDATE
        CALL ERRMOMENT (CMOM,ERROR)
*            ---------
        MESMOM = 0
      ELSE
        M      = (NOVMES+12-MES)/12
        KASIAN = (mod(IGOD+3,4) + (MES+21)/12 + M - 1) /4
        IDEN   = IDEN + KDM(MES) + 365*M + KASIAN
        MESMOM = IDEN*86400 + IHMS - IHMS/10000*2400 - IHMS/100*40
*       ------
*           write (*,*) 'idate iden',idate,iden
      END IF

      RETURN
      END
