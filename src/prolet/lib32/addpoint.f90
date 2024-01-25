SUBROUTINE ADDPOINT (N,LINE)
! Adds "point" at the tail of LINE, if "point" is missing in LINE
   Implicit none
   INTEGER(4), INTENT(IN) ::  N
   INTEGER(4) ::  M
   CHARACTER (LEN=N), INTENT(INOUT) :: LINE

   IF (INDEX(LINE,'.').LE.0) THEN
      M = LEN_TRIM(LINE) + 1
      IF (M > N)  STOP 'Trap in ADDPOINT: M>N'
      LINE(M:M) = '.'
   END IF
   RETURN
END