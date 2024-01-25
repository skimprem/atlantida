      SUBROUTINE ADDPOINT (N,LINE)
*     ===================
* Adds "point" at the tail of LINE, if "point" is missing in LINE
      Implicit none
      INTEGER*4  N
      INTEGER*2  M
      CHARACTER (LEN=N) LINE

      IF (index(LINE,'.').LE.0) THEN
        M = len_trim (LINE) + 1
        IF (M.GT.N)  STOP 'Trap in ADDPOINT: M>N'
        LINE(M:M) = '.'
      END IF
      RETURN
      END