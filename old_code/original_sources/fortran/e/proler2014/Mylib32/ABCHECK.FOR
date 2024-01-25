      SUBROUTINE ABCHECK (PARSET,PARNAME,NALLOW,ALLOW,LINE,ERROR)
*     ==================  --------------------------> <---------
      Implicit none
      INTEGER*4    NALLOW, J
      CHARACTER*1  PARSET
      CHARACTER(LEN=NALLOW) ALLOW
      CHARACTER*16 PARNAME
      CHARACTER*60 LINE
      LOGICAL*4    ERROR

      ERROR = .TRUE.
      DO  J=1,NALLOW
        IF (PARSET.EQ.ALLOW(J:J))  ERROR =.FALSE.
      END DO

      IF (ERROR) THEN
        WRITE (LINE,"('Invalid',A17,'  Valid:',A2,5(',',A2,:))")
     1         PARNAME, (ALLOW(J:J),J=1,NALLOW)
      END IF

      RETURN
      END
