      FUNCTION RDKEY ( )
*     ==============
      Implicit none
      INTEGER*2   RDKEY
      CHARACTER*1 CKEY, GETCHARQQ

      CKEY  = getcharqq()
      RDKEY = ichar(CKEY)
      IF (RDKEY.EQ.#00.OR.RDKEY.EQ.#E0) THEN
        CKEY  = getcharqq()
        RDKEY = ichar(CKEY) + 256
      END IF

      RETURN
      END
