      SUBROUTINE CAPLET (N,LINE)
*     =================
*               Changes small letters with capital ones
      Implicit none
      INTEGER*4   N
      INTEGER*2   L, K
      CHARACTER(LEN=N) LINE
      CHARACTER*1 CH

      DO  L=1,N
        CH = LINE(L:L)
        K  = ichar(CH)
        SELECT CASE (K)
        CASE (97:122, 160:175)
          K = K - 32
        CASE (224:239)
          K = K - 80
        END SELECT
        CH = char(K)
        LINE(L:L) = CH
      END DO
      RETURN
      END
