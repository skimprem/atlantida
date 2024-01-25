      CHARACTER*(*) FUNCTION GET_EXT (FILNAM)
*                   ================
      Implicit none
      CHARACTER*(*) FILNAM
      INTEGER*2     M
      INTEGER*4     N, L0/0/
      LOGICAL*4     TRU/.TRUE./
      CHARACTER*78  DIAGN      

      GET_EXT = ' '
      M = index(FILNAM,'.',TRU)
      IF (M.GT.48) THEN
        FILNAM = trim(FILNAM)
        DIAGN  = 'Invalid Filename '//FILNAM
        N      = len(DIAGN) + 12
**        CALL STOP666 (N,DIAGN,L0)
*            -------
      END IF
      IF (M.GT.0) THEN
        GET_EXT = FILNAM(M+1:)
        N = len_trim (GET_EXT)        
        CALL CAPLET (N,GET_EXT)
*            ------
      END IF
      RETURN
      END
