      SUBROUTINE OPEWAV (NW,FILFRM,FILBIN,EXIS14,PRWAVE,IUN4,IUN14,LP)
*     =================
      USE MSFLIB
      Implicit none
      INTEGER*4     NW, IUN4, IUN14, LP,  L, L53/53/
      INTEGER*2     J
      CHARACTER*1   PRWAVE
      CHARACTER*5   ACT14/'READ'/
      CHARACTER*48  FILFRM, FILBIN
      CHARACTER*260 FULLNAME
      CHARACTER*80  LINE
      CHARACTER*53  MISS/'File "Tide Potential Development" Missing'/
      LOGICAL*4     EXIS14, TRU/.TRUE./

      L = -IUN14
      CALL HELP (FILBIN,L)
*          ----
      IF (L.EQ.0) THEN
        EXIS14 = .TRUE.
        INQUIRE (UNIT=IUN14,NAME=FULLNAME)
        CLOSE (IUN14)         ! It must be opened as Binary
*       -----	  	  
      ELSE
        EXIS14 = .FALSE.
        L = -IUN4
*                       write (*,*) 'filfrm',filfrm
        CALL HELP (FILFRM,L)
*            ----
        IF (L.NE.0)  CALL STOP666 (L53,MISS,LP)
*                         -------
        INQUIRE (UNIT=IUN4,NAME=FULLNAME)
        L = index(FULLNAME,'.',TRU)
        FULLNAME(L-1:L-1) = 'B' 	
        ACT14  = 'WRITE'
      END IF
*                       write (*,*) 'fullname',fullname
      OPEN (UNIT=IUN14,FILE=FULLNAME,FORM='BINARY',ACTION=ACT14)
*     ----
* READING FILE HEADER FROM TIDAL POTENTIAL FILE
      IF (EXIS14) THEN
        READ (IUN14)  LINE
      ELSE
        READ (IUN4,"(A80)")  LINE
        WRITE (IUN14) LINE
      END  IF
*     WRITE (LP,"(1X,A80)")  LINE
*     WRITE (*, "(1X,A80)")  LINE

      DO  J=1,1000              ! RE-WRITING COMMENTS TILL 'C****'
        IF (EXIS14) THEN
          READ(IUN14)  LINE
        ELSE
          READ(IUN4,'(A80)')  LINE
          WRITE (IUN14)  LINE
        END IF
        IF (PRWAVE.EQ.'Y')  WRITE (LP,"(A81)")  LINE
        IF (LINE(:5).EQ.'C****')  EXIT
      END DO

      IF (EXIS14) THEN
        READ (IUN14)  NW
      ELSE
        READ  (IUN4,"(I5)") NW
        WRITE (IUN14) NW
      END IF

      RETURN
      END
