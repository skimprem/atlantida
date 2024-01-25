SUBROUTINE NAMENUMR (NAME,NUMR,LP)
!     ===================  ---> <--- ->
!     INPUT:
! NAME - Wave name
!     OUTPUT:
!  NUM - Tamura's number of a wave

   CHARACTER(4) :: NAME,  NAM(34)
   INTEGER(2) :: NUMR
   INTEGER(4) :: LP,  NUM(34), J, N=34, L4=4, L34=34
   LOGICAL(4) :: FOUND
   DATA  NAM/'M2',      'M0S0',    'K1',       'S2',     'O1',&
   &'P1',      'N2',      'MF',       'K2',     'MM',&
   &'SSA',     'Q1',      'NI2',      'MTM',    'M1',&
   &'J1',      'MI2',     'L2',       'T2',     '2N2',&
   &'OO1',     'MSM',     'RO1',      'MSF',    'M3',&
   &'SA',      'SIG1',    'PI1',      '2Q1',    'FI1',&
   &'EPS2',    'LMB2',    'S1',       'R2'/,&
   &NUM/900,           1,      560,        987,      446,&
   &540,         850,      131,       1003,       62,&
   &26,         391,      866,        186,      508,&
   &609,         815,      952,        982,      801,&
   &654,          46,      409,        106,     1151,&
   &14,         359,      535,        344,      579,&
   &775,         943,      550,        993/

   CALL CAPLET (L4,NAME)
!          ------
!                     write (*,*) ' |',name,'|'
   FOUND = .FALSE.
   DO  J=1,N
      IF (NAME.EQ.NAM(J)) THEN
         FOUND = .TRUE.
         EXIT
      END IF
   END DO
!*      IF (.NOT.FOUND)  CALL STOP666 (L34,'Invalid Wave name '//NAME,LP)
!                           -------
   NUMR  = NUM(J)
   RETURN
END
