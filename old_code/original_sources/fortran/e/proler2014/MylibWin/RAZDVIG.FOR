      SUBROUTINE RAZDVIG (N,NAME,TEXT,BORDER,ERROR,LINE)
*     ==================
* Separation of left and right substring of TEXT apart

      Implicit none
      INTEGER*2        N,  M
      CHARACTER(LEN=N) NAME, TEXT
      CHARACTER*1      BORDER
      LOGICAL*4        ERROR
      CHARACTER*78     LINE

      ERROR = .FALSE.
      TEXT = adjustl(TEXT)
      M = index (TEXT(1:N),BORDER)
      IF (M.LE.0) THEN
        ERROR = .TRUE.
        LINE  = 'Missing "'//BORDER//'" as SEPARATOR in '//NAME
      ELSE
        TEXT(M:M) = ' ' 
        TEXT(1:M) = adjustl (TEXT(1:M))
        TEXT(M:N) = adjustr (TEXT(M:N))
*       TEXT(M:N) = adjustr (TEXT(M:N-1))
* (it is better if a byte for ADDPOINT is need to call RAZDVIG with N-1)
      END IF
      RETURN
      END


