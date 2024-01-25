      CHARACTER*(*) FUNCTION SUFFIX (FILNAM,SUFF)
*                   ===============
* The point can be absent in FILNAM but must be in SUFF.
      Implicit none
      CHARACTER*(*) FILNAM
      CHARACTER*(*) SUFF
      LOGICAL*4     TRU/.TRUE./
      INTEGER*2     MP, NP, K, MF, MT, NF, NT
      CHARACTER*3   EXT

      MF = len(FILNAM)           
      MT = len_trim(FILNAM)
* MP - Position of the last point in FILNAM
      MP = index(FILNAM,'.',TRU)
      IF (MP.LE.0) THEN
        MP = MT + 1
        MT = MT + 1
        FILNAM(MT:MT) = '.'
      END IF

      NF = len(SUFF)
      NT = len_trim(SUFF)
* NP - Position of the point in SUFF
      NP  = index(SUFF,'.')
*               write (6,*) 'filnam=',filnam
*               write (6,*) '  suff=',suff
*               write (6,*) 'mf',mf,' mt',mt,' mp',mp
*               write (6,*) 'nf',nf,' nt',nt,' np',np
      K   = min0(MP-1,MF-3-NP)
      EXT = FILNAM(MP+1:)
      IF (NP.LT.NF-4.AND.SUFF(NP+1:).NE.' ')  EXT = SUFF(NP+1:)
      SUFFIX = FILNAM(1:K)//SUFF(1:NP)//EXT
*               write (6,*) 'filnam=',filnam
*               write (6,*) 'suffix=',suffix
      RETURN
      END
