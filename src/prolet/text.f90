! PROLET: text and error helpers (from the original mprolet.f90).
module prolet_text
   use prolet_errors
   implicit none
contains

SUBROUTINE STOPREAD (DIAGN,FILNAM,NUMLIN)
!     ===================
! Read error (DIAGN = 'ERROR') or unexpected end (DIAGN = '-EOF-') of FILNAM.
! NUMLIN=0   '(first lines)'
! NUMLIN=-1  ' '
! The original only built the message here (its STOP666 call was commented
! out) and went on; the error is raised now.
   Implicit none
   CHARACTER(5) ::   DIAGN
   CHARACTER*(*) FILNAM
   INTEGER(4) ::     NUMLIN,  L
   CHARACTER(1100) :: LINE

   LINE = DIAGN//' at reading File '//trim(FILNAM)
   L = len_trim(LINE) + 1
   IF (NUMLIN.GT.0)  WRITE (LINE(L:),"('. Line',I9)")  NUMLIN
   IF (NUMLIN.EQ.0)  LINE(L:) = ' (first lines)'
   CALL RAISE (trim(LINE), 3)
END

SUBROUTINE CAPLET (N,LINE)
!               Changes small letters with capital ones
   Implicit none
   INTEGER(4) ::   N
   INTEGER(2) ::   L, K
   CHARACTER(LEN=N) :: LINE
   CHARACTER(1) :: CH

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

SUBROUTINE INS0 (N,LINE)
! Convertion  ' -.' ---> '-0.'  and   ' .' ---> '0.'
   Implicit none
   INTEGER(4) ::  N
   INTEGER(2) ::  J
   CHARACTER (LEN=N) :: LINE
   IF (N.GT.1) THEN
      IF (LINE(1:2).EQ.' .')  LINE(1:1) = '0'
   END IF
   IF (N.GE.3) THEN
      DO  J=3,N
         IF (LINE(J:J).EQ.'.') THEN
            IF (LINE(J-2:J-1).EQ.' ')  LINE(J-1:J-1) = '0'
            IF (J.GT.3) THEN
               IF (LINE(J-3:J-1).EQ.'  -')  LINE(J-2:J-1) ='-0'
            END IF
         END IF
      END DO
   END IF
   RETURN
END

SUBROUTINE WRDATTIM (PRGNAM,LP)
! If LP<0  "blanks" instead of "tildas"
! Writes PRGNAM and current date and time to file LP
   Implicit none
   INTEGER(4) ::    LP,  LPR, L
   CHARACTER(*) :: PRGNAM
   CHARACTER(20) :: LINE
   CHARACTER(40) :: FMTOUT
!                          123456789 123456789 123456789 1234567890
   FMTOUT="(/Ann,1X,mm('~'),1X,2(A4,1X),A2,':',A2/)"
   LPR = iabs(LP)
   FMTOUT(14:14) = '~'
   IF (LP.GT.0)  FMTOUT(14:14) = ' '
   L = len_trim(PRGNAM)
   L = max0(L,1)
   WRITE (FMTOUT(4:5),  "(I2)")  L
   WRITE (FMTOUT(10:11),"(I2)")  60-L
   call date_and_time (LINE(1:8),LINE(11:20))
   WRITE (LPR,FMTOUT)  PRGNAM,&
   &LINE(1:4),LINE(5:8),LINE(11:12),LINE(13:14)
   RETURN
END

SUBROUTINE STOP666 (L,TEXT,LP)
! Fatal error TEXT; also written to the protocol LP (if LP > 0).
   Implicit none
   INTEGER(4) ::        L, LP
   CHARACTER(LEN=L) :: TEXT

   IF (LP.GT.0) THEN
      WRITE (LP,*)  TEXT
      WRITE (LP,*) ' '
   END IF
   CALL RAISE (trim(TEXT))
END

SUBROUTINE NOTEST (LP)
   INTEGER(4) :: LP
   CHARACTER(LEN=:), ALLOCATABLE :: LINE
   LINE = 'This component has never been tested !!!'
   WRITE (LP, "(' *** ',A40)")  LINE
   RETURN
END

end module prolet_text
