      SUBROUTINE SMALET (N,LINE)
*     =================
*               Changes capital letters with small ones
      Implicit none
      INTEGER*4   N
      INTEGER*2   L, K
      CHARACTER (LEN=N) LINE
      CHARACTER*1 CH

      DO  L=1,N
        CH = LINE(L:L)
        K  = ichar(CH)
        SELECT CASE (K)
        CASE (65:90, 128:143)
          K = K + 32
        CASE (144:159)
          K = K + 80
        END SELECT
        CH = char(K)
        LINE(L:L) = CH
      END DO

      RETURN
      END
