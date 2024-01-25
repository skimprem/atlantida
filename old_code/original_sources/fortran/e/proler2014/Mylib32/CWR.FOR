      SUBROUTINE CWR (KTO,IGOD,IGOD2)
*     ==============
      USE MSFLIB
      Implicit none
      INTEGER*1    ISYMC, KVA(36), KVARUS(36), KVAL(36)
      INTEGER*2    I, J, NK, NM,
     1             IDUMMY2, K0/0/, k2/2/, k60/60/, k18/18/, k80/80/
      INTEGER*4    IGOD, IGOD2,  L27/27/, L43/43/
      CHARACTER*1  CHRM
      CHARACTER*2  KTO                    ! KTO = 'B ', 'BA', 'Å ' ®´® 'ÅÄ'
      CHARACTER*4  KOGDA,  MASK/'li M'/
      CHARACTER*5  KOGDA2
      CHARACTER*39 TEXT
      EQUIVALENCE  (CHRM,ISYMC), (TEXT,KVAL(1))

      DATA KVA /68, 42,    9, 109,  41, 71,  97, 99, 46,  6, 89, 44,
     1          30, 26,   75,  52,  64, 73, 108, 99, 58, 71, 97, 43,
     2          13,  7,   65,  62,   5, 12,  86, 44, 64, 73, 17,116/,
     3   KVARUS/68, 42,    9, 109, -15, 71, -96, 99,-19,-57,-49,-83,
     4        -115, -61,-120, -28,  64, 73, -85, 99,-18, 71,-96,-87,
     5         -52, -60,-128, -84,-128,-52,-126,-19, 64, 73, 17,116/

      NK = 9
      NM = 4

      IDUMMY2 = setcolor (k0)
      WRITE (KOGDA,"(I4.4)")  IGOD+1990
      KOGDA2 = ' '
      IF (IGOD2.NE.0)  WRITE (KOGDA2,"('-'I4.4)")  IGOD2 + 1990
      DO I=1,NK
        DO  J=1,NM
          CHRM = MASK(J:J)
          IF (KTO(1:1).EQ.'B')  KVAL(NM*I-NM+J) =
     1              IEOR (ISYMC,KVA(NM*I-NM+J))
          IF (KTO(1:1).EQ.'Å')  KVAL(NM*I-NM+J) =
     1              IEOR (ISYMC,KVARUS(NM*I-NM+J))
        END DO
      END DO
      IF (KTO.EQ.'BA'.OR.KTO.EQ.'ÅÄ')
     1      CALL WRGTXT (k2,k60,k18,L43,TEXT(1:34)//KOGDA//KOGDA2)
*                ------
      IF (KTO.EQ.'B '.OR.KTO.EQ.'Å ')
     1      CALL WRGTXT (k2,k80,k18,L27,TEXT(1:17)//TEXT(34:34)//
*                ------
     2                   KOGDA//KOGDA2)
      RETURN
      END
