FUNCTION SUFFIX (FILNAM,SUFF)
! The point can be absent in FILNAM but must be in SUFF.
   Implicit none
   CHARACTER(LEN=:), ALLOCATABLE :: SUFFIX
   CHARACTER*(*) FILNAM
   CHARACTER*(*) SUFF
   LOGICAL(4) ::     TRU
   INTEGER(2) ::     MP, NP, K, MF, MT, NF, NT
   CHARACTER(3) ::   EXT

   TRU=.TRUE.

   MF = len(FILNAM)
   MT = len_trim(FILNAM)
! MP - Position of the last point in FILNAM
   MP = index(FILNAM,'.',TRU)
   IF (MP.LE.0) THEN
      MP = MT + 1
      MT = MT + 1
      FILNAM(MT:MT) = '.'
   END IF

   NF = len(SUFF)
   NT = len_trim(SUFF)
! NP - Position of the point in SUFF
   NP  = index(SUFF,'.')
   K   = min0(MP-1,MF-3-NP)
   EXT = FILNAM(MP+1:)
   IF (NP.LT.NF-4.AND.SUFF(NP+1:).NE.' ')  EXT = SUFF(NP+1:)
   SUFFIX = FILNAM(1:K)//SUFF(1:NP)//EXT
   RETURN
END FUNCTION


