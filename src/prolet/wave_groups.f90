! PROLET: wave groups of PROLET.GRW (delta-factors and ocean loading).
module wave_groups
   use prolet_errors
   use prolet_text
   implicit none
contains

SUBROUTINE INLISP (FILNAM,NW,AMPLW1,FREQW,BODYW,FAZSM,&
NGR,NAMEGR,AMPFACTOR,FAZSHIFT,N1,N2,&
fazshift1,NWOCN,NAMEWAV,AMPOCN,FAZOCN,NUMROCN,&
CUNIT,MGRW,MOUT,LP,HSM,AMPFACTOROC,FAZSHIFTOC,kodsm)
! Reads the wave groups and the ocean waves of PROLET.GRW, copies them to
! RESULTS.DAT and RESULTS.PRN and finds the wave numbers of the groups.
! NGR     - Number of wave groups
! AMPFACTOR - Delta-factors
! FAZSHIFT  - Phase shifts
! N1,N2     - Order numbers "From'-"To"
! NWOCN   - Number of waves to compute OCL effect
! NAMEWAV -   Names waves
! AMPOCN  -   Amplitudes
! FAZOCN  -   Phase shifts
! NUMROCN -   Order numbers
! (The original also filled a table for a dialog window, LIST, and passed
! screen coordinates, IYC; both are removed.)
   IMPLICIT NONE
   integer(1) :: kodsm
   INTEGER(4) ::  NW, NGR, NWOCN, MGRW, MOUT, LP,  JGR, IW, IERR, LMIN1=-1
   INTEGER(2) :: N1(NGR), N2(NGR), NUMROCN(NWOCN)
   REAL(8) :: AMPFACTOR(NGR), FAZSHIFT(NGR),AMPFACJ, FAZJ,FAZSHIFT1(NGR),&
   AMPOCN(NWOCN), FAZOCN(NWOCN),AMPFACTOROC(NGR),FAZSHIFTOC(NGR),DAM(1), BOD(1),&
!                   DAM and BOD are need only for interface to MAINWAVE
!                   (ETERNA uses them as arrays)
   AMPLW1(NW), FREQW(NW), BODYW(NW),FAZSM(NW),HSM(NW),&
   FREQSTA, FREQFIN, RADIAN=57.295779513082320d0
   real(8), allocatable, dimension(:) :: FREQ
   CHARACTER(1) :: RIGID
   CHARACTER(5) :: CHEOF
   CHARACTER(8) :: CUNIT
   CHARACTER(*) :: FILNAM
   CHARACTER(6)  NAMEGR(NGR), NAMEWAV(NWOCN)
   CHARACTER(60), allocatable, dimension(:) :: TXTGR
   LOGICAL(4) :: FREQLI
   logical(4), allocatable, dimension(:) :: TAKEN
   CHARACTER(80) :: LINE, LINE1

   RIGID='R'
   CHEOF='-EOF-'
   LINE=' '
   LINE1=' '
   FREQLI=.TRUE.
   ALLOCATE(TXTGR(NGR), TAKEN(NW), FREQ(NGR), STAT=IERR)
   AMPFACTOR = 1.d0         ! alltogether
   FAZSHIFT  = 0.d0         ! alltogether
   fazshift1=0.d0

!|NAME    NT1  NT2  NC1 NC2    DELTA      FAZE
!|Q1      282  424  129 193   1.0000     0.000
!|O1      425  482  194 219   1.0000     0.000
!|123456789 123456789 123456789 123456789 123456
   REWIND (MGRW)

   IF (NGR > NW) THEN
      CALL RAISE ('Too many wave groups in '//trim(FILNAM))
      RETURN
   END IF
   DO  WHILE (LINE(1:4).NE.'C***')
      READ (MGRW,"(A4)",IOSTAT=IERR)  LINE
      IF (IERR.NE.0) THEN
         CALL STOPREAD (CHEOF,FILNAM,LMIN1)
         RETURN
      END IF
   END DO
   READ (MGRW,"(A)",IOSTAT=IERR)

!                             BODY
!                          ~~~~~~~~~~
   DO JGR=1,NGR
      READ (MGRW,"(A60)",IOSTAT=IERR)  TXTGR(JGR)
      IF (IERR.NE.0) THEN
         CALL STOPREAD (CHEOF,FILNAM,LMIN1)
         RETURN
      END IF
      LINE1=TXTGR(JGR)
      READ(LINE1(36:42),'(F10.6)',IOSTAT=IERR) HSM(JGR)
      IF (IERR.NE.0) THEN
         CALL RAISE ('Invalid wave group in '//trim(FILNAM)//': '//trim(TXTGR(JGR)), 3)
         RETURN
      END IF
   END DO

   WRITE (MOUT,"(I5)") NGR
   WRITE (MOUT,"(A60)") (TXTGR(JGR),JGR=1,NGR)
   WRITE (LP,  "(A60)") (TXTGR(JGR),JGR=1,NGR)

   WRITE (LP,  *) ' '
   WRITE (MOUT,*) ' '

   DO  JGR=1,NGR
      LINE=TXTGR(JGR)
      CALL FREQNUMBR (FILNAM,TXTGR(JGR),NW,FREQW,&
      &AMPFACJ,FAZJ,NAMEGR(JGR),FREQSTA,FREQFIN,N1(JGR),N2(JGR))
      IF (FAILED()) RETURN
      AMPFACTOR(JGR) = AMPFACJ
      FAZSHIFT(JGR)  = FAZJ
      FAZSM(JGR)=FREQSTA
      IF (kodsm==0) THEN
         AMPFACTOROC(JGR) = AMPFACJ
         FAZSHIFTOC(JGR)  = FAZJ
      ELSE
         FAZSHIFT1(JGR)  = FAZJ
      END IF

! SEARCH for RIGID Earth tide amplitude DAM, frequency FREQ
!        of the main wave in the group
! CHECK of an OVERLAP
      TAKEN = .FALSE.      ! All together
      CALL MAINWAVE (NW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,CUNIT,&
      &JGR,NAMEGR(JGR),AMPFACTOR(JGR),FAZSHIFT(JGR),&
      &FREQLI,FREQSTA,FREQFIN,N1(JGR),N2(JGR),&
      &DAM(1),FREQ(JGR),BOD(1),LINE,LP,kodsm)
      IF (kodsm==0) THEN
         FAZSHIFTOC(JGR)  = FAZSHIFTOC(JGR) / RADIAN
      ELSE
         FAZSHIFT(JGR)  = FAZSHIFT(JGR) / RADIAN
      END IF
   END DO

!                             OCEAN
!                          ~~~~~~~~~~~
   IF (NWOCN.GT.0) THEN
      LINE = ' '
      DO
         READ  (MGRW,"(A70)",IOSTAT=IERR)  LINE
         IF (IERR.NE.0) THEN
            CALL STOPREAD (CHEOF,FILNAM,LMIN1)
            RETURN
         END IF
         IF (LINE(1:4).EQ.'C***')  EXIT
         WRITE (MOUT,"(A70)",IOSTAT=IERR)  LINE
      END DO
      READ (MGRW,"(A)",IOSTAT=IERR)
      WRITE (MOUT,"(I5)")  NWOCN

      DO  IW=1,NWOCN
         READ  (MGRW,"(A11,2F10.6)",IOSTAT=IERR)  LINE,AMPOCN(IW),FAZOCN(IW)
         IF (IERR.NE.0) THEN
            CALL STOPREAD (CHEOF,FILNAM,LMIN1)
            RETURN
         END IF

         WRITE (MOUT,"(A11,2F12.6)")  LINE,AMPOCN(IW),FAZOCN(IW)
         LINE = adjustl(LINE)
         NAMEWAV(IW) = LINE(1:4)
         CALL NAMENUMR (NAMEWAV(IW),NUMROCN(IW))
         IF (FAILED()) RETURN
         FAZOCN(IW)  = FAZOCN(IW) / RADIAN
      END DO
   END IF

   DEALLOCATE (FREQ, TAKEN, TXTGR, STAT=IERR)
   RETURN
END

SUBROUTINE READGRWOPIS (FILNAM,NGR,LINE,MGRW,MOUT)
! READING COMMENTS FROM GRW-FILE AND NUMBER OF WAVES (WAVE GROUPS)
   Implicit none
   INTEGER(4) ::   NGR, MGRW, MOUT,&
   &JL, LOUT, IERR, L1=1, LMIN1=-1
   CHARACTER(*) :: FILNAM
   CHARACTER(*) :: LINE
   CHARACTER(5) :: CHERR, CHEOF

   CHERR='ERROR'
   CHEOF='-EOF-'

   LOUT = iabs(MOUT)
   LINE = ' '
   IF (MOUT.GT.0)  WRITE (MOUT,*) ' '
   JL = 0
   DO
      JL = JL + 1
      READ (MGRW,"(A70)",IOSTAT=IERR)  LINE
      IF (IERR.NE.0) THEN
         CALL STOPREAD (CHEOF,FILNAM,LMIN1)
         RETURN
      END IF
      IF (LINE(1:4).EQ.'C***')  EXIT
      IF (MOUT.GT.0)  WRITE (LOUT,"(A70)")  LINE
      CALL CAPLET (L1,LINE)
!            ------
   END DO

   JL = JL + 1
   READ (MGRW,"(A5)",IOSTAT=IERR)  LINE
   IF (IERR.NE.0) THEN
      CALL STOPREAD (CHEOF,FILNAM,JL)
      RETURN
   END IF
   READ (LINE,"(I5)",IOSTAT=IERR)  NGR
   IF (IERR.NE.0 .OR. NGR.LT.0 .OR. (MOUT.GT.0 .AND. NGR.EQ.0)) THEN
      CALL STOPREAD (CHERR,FILNAM,JL)
      RETURN
   END IF
!*      IF (NGR.GT.MAXGR) THEN
!*        WRITE (LINE,"('Number of wave groups exceeds',I6)")  MAXGR
!*        CALL STOP666 (L47,LINE,LOUT)
!            -------
!*      END IF
   RETURN
END

SUBROUTINE FREQNUMBR (FILGRP,LINE,NW,FREQW,&
&CORD,CORF,NAMEGR,FREQSTA,FREQFIN,NSTA,NFIN)
!                           <------------------------ ->
! Input of Group Frequencies "From - To", CORD, CORF, NAMEGR  (by reading LINE)
! and convertion of Frequencies to Wave Numbers

! MGRP - File .GRP

!|123456789 123456789 123456789 123456789 123456789 1234567890
!|TIDALPARAM=  0.000000  0.600000   1.00000    0.0000 long
!|TIDALPARAM=  0.600001  0.910000   1.07986   -21.834 Q1
!| ...
!|TIDALPARAM=  3.500001  7.000000  40.27826   -176.84 M4M6
!      USE MSFLIB
   Implicit none
   CHARACTER*(*) FILGRP
   CHARACTER(60) :: LINE
   INTEGER(4) :: NW, IERR
   INTEGER(2) :: NSTA, NFIN,  IW
   REAL(8) ::    FREQW(NW), CORD, CORF, FREQSTA, FREQFIN
   CHARACTER(6) :: NAMEGR
   LOGICAL(4) :: FOUND


   READ (LINE,"(11X,4F10.6,1X,A6)",IOSTAT=IERR)&
   &FREQSTA,FREQFIN,CORD,CORF,NAMEGR


   IF (IERR.NE.0) THEN
      CALL RAISE ('Invalid wave group in '//trim(FILGRP)//': '//trim(LINE), 3)
      RETURN
   END IF

   IF (FREQFIN.LT.FREQSTA) THEN
      CALL RAISE ('Invalid wave group in '//trim(FILGRP)//': '//trim(LINE)//&
                  '   Freq-2 < Freq-1', 3)
      RETURN
   END IF
!                    write (lp,*)  line

!                    write (lp,*) 'freqsta-nfin',freqsta,freqfin
!     FREQSTA = FREQSTA * PI12        ! ----> radian/hour
!     FREQFIN = FREQFIN * PI12
!                    write (lp,*) '          ',freqsta,freqfin
   FOUND = .FALSE.
   DO  IW=1,NW
      IF (FREQSTA.LE.FREQW(IW)) THEN
         FOUND = .TRUE.
         NSTA  = IW
         EXIT
      END IF
   END DO
   IF (.NOT.FOUND) THEN
      CALL RAISE ('Invalid frequency '//LINE(12:21)//' in '//trim(FILGRP), 3)
      RETURN
   END IF

!                    write (lp,*) 'freqfin',freqfin
   FOUND = .FALSE.
   DO  IW=NSTA,NW
!                    write (lp,*) 'freqw(iw)',iw,freqw(iw)
      IF (FREQFIN.LT.FREQW(IW)) THEN
         FOUND = .TRUE.
         NFIN  = IW - 1
         EXIT
      END IF
   END DO
   IF (.NOT.FOUND)  NFIN = NW
!       LINE = 'Invalid frequency '//LINE(22:31)
!       CALL STOP666 (L40,LINE,LP)
!           -------
!     END IF
!                if (iw.le.nw) write (lp,*) 'freqw(iw)',iw,freqw(iw)
!                              write (lp,*) 'nsta nfin',nsta,nfin
!                              if (.not.found)  pause 'debug'
   RETURN
END

SUBROUTINE MAINWAVE (NW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,&
&CUNIT,JGR,NAMEGR,AMPLFAC,FAZSHIFT,FREQGRP,&
&FREQSTA,FREQFIN,NSTA,NFIN,&
&DAM,FREQ,BOD,LINE,LP,kodsm)
! 1.Search the MAIN WAVE in the given group and get its
!     amplitude DAM, frequency FREQ and amplitude factor BODYW.
! 2. Check of an OVERLAP amongst wave groups.
! 3. Output of table with parameters of MAIN WAVE in each group.

! FREQW - in Degrees/Hour
! FREQ  - in Cycles /Day

   Implicit none
   INTEGER(4) :: NW, JGR, LP
   INTEGER(2) :: NSTA, NFIN, IW
   REAL(8) ::    AMPLFAC, FAZSHIFT, DAM,dam1, FREQ, BOD
   REAL(8) :: AMPLW1(NW),FREQW(NW), BODYW(NW), FREQSTA, FREQFIN
   LOGICAL(4) :: FREQGRP, TAKEN(NW)
   CHARACTER(1) ::  RIGID
   CHARACTER(6) ::  NAMEGR
   CHARACTER(8) ::  CUNIT
   CHARACTER(24) :: EDITGRP
   CHARACTER(64) :: LINE    ! Work string
   integer(1) ::    kodsm

   EDITGRP='.  Edit file .GRP please'

   if (kodsm==2 .or. kodsm==3 .or. kodsm==4) cunit='mm'
   if (kodsm==5 .or. kodsm==6) cunit='nrad'
   IF (kodsm==7 .or. kodsm==8 .or. kodsm==9) cunit='nstr'
   IF (NFIN.LT.NSTA.OR.NFIN.GT.NW) THEN
      WRITE (LP,"(' Group',I5,'. Wave numbers:',I5,' -',I4)") JGR,NSTA,NFIN
      LINE = 'Invalid Wave Number(s) In Group '//NAMEGR//EDITGRP
!*        CALL STOP666 (L74,LINE,LP)
!            -------
   END IF
!**	open (77777, file='a.txt')
   DAM   = -1.d20
   DAM1   = -1.d20
   DO  IW=NSTA,NFIN
!              write (LP,"(3i6,2f15.6)") iw,nsta,nfin,amplw(iw),bodyw(iw)
! Check of overlap:
      IF (.NOT.TAKEN(IW)) THEN
         TAKEN(IW) = .TRUE.
      ELSE
         WRITE (LINE,"('Wave',I5,&
         &                 ' listed TWICE (and others may be)')")  IW
!*          CALL STOP666 (L78,LINE,LP)
!              -------
      END IF
! Search of maximum AMPLW
!       BODYW(IW) = AMPLFAC
!**      write (77777, *) nsta,' ',nfin,' ',amplw1(iw),' ',namegr
      IF (RIGID.EQ.'R')  BODYW(IW) = 1.d0
      IF (AMPLW1(IW).GT.DAM) THEN
         DAM  = AMPLW1(IW)
         FREQ = FREQW(IW)
         BOD  = BODYW(IW)
      END IF
   END DO
   dam1=dam
   if (kodsm==2 .or. kodsm==3 .or. kodsm==4 .or.kodsm==5 .or.&
   &kodsm==6)  then
      IF (JGR.EQ.1) THEN
         write (lp,'(" ")')
         WRITE (LP,"(23X,'MAIN WAVE theoretic parameters '/&
         &    9X,'Delta-factors and phase lags for the Earth with ocean'/)")
         IF (FREQGRP) THEN

            WRITE (LP,113)  CUNIT
!| N Wave   <------- From...To ------->     AMPL.    FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
!| N Wave       From-To       From-To       AMPL     FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
113         FORMAT ('   N Wave   <------- From...To ------->       AMPL.',&
            &'          FREQUENCY        '/&
            &'     Group     Cycle/Day        Numbers   ',A12,&
            &'       Cycle/Day         '  )
         ELSE
            WRITE (LP,114)  CUNIT
114         FORMAT (69X,'Wahr-Dehant'/&
            &'   N Wave   From - To        ',&
            &'Amplitude  Fase Del.    DELTA'/&
            &6X,'Group',A23,'  Cycle/Day    ')
         END IF
      END IF
!|   N Wave              From-To             AMPL.    FREQUENCY  Freq_Transf_Function
!|     Group       Cycle/Day       Numbers  nm/s**2    Cycle/Day     Delta     Deg.
!|   1. Q1     0.501370 0.911390 282- 424   56.009266   0.893244   1.000000   0.000000   1.152572

      WRITE (LINE,"(I4)") NFIN
      LINE = adjustl(LINE)
!	WRITE(*,*) OCNOUT
!	PAUSE' '

   else
      IF (JGR.EQ.1) THEN
         write (lp,'(" ")')
         WRITE (LP,"(23X,'MAIN WAVE theoretic parameters '/&
         & 9X,'Delta-factors and phase lags for the Earth with ocean'/)")
         IF (FREQGRP) THEN

            WRITE (LP,115)  CUNIT
!| N Wave   <------- From...To ------->     AMPL.    FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
!| N Wave       From-To       From-To       AMPL     FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
115         FORMAT ('   N Wave   <------- From...To ------->       AMPL.',&
            &'          FREQUENCY        Amplitude        Phase Lag.'/&
            &'     Group     Cycle/Day        Numbers   ',A12,&
            &'       Cycle/Day         Factor          Deg.'  )
         ELSE
            WRITE (LP,116)  CUNIT
116         FORMAT (69X,'Wahr-Dehant'/&
            &'   N Wave   From - To       AMPL.    FREQUENCY  ',&
            &'Amplitude  Fase Del.    DELTA'/&
            &6X,'Group',A23,'  Cycle/Day    Factor     Deg.')
         END IF
      END IF
!|   N Wave              From-To             AMPL.    FREQUENCY  Freq_Transf_Function
!|     Group       Cycle/Day       Numbers  nm/s**2    Cycle/Day     Delta     Deg.
!|   1. Q1     0.501370 0.911390 282- 424   56.009266   0.893244   1.000000   0.000000   1.152572

      WRITE (LINE,"(I4)") NFIN
      LINE = adjustl(LINE)
!	WRITE(*,*) OCNOUT
!	PAUSE' '
   endif
   ! The original looked here for the group in the scratch files waf.txt
   ! and deltaf.txt; the loops never ran (components 0..6) or crashed
   ! (components 7..9).  Removed.
   if (kodsm==2 .or. kodsm==3 .or. kodsm==4 .or.kodsm==5 .or.&
   &kodsm==6 .or. kodsm==7 .or. kodsm==8 .or. kodsm==9 ) then
      IF (KODSM==7 .or. kodsm==8 .or. kodsm==9) THEN
         dam= dam1*amplfac
         fazshift=0.d0
         freq=0.d0
      endif
      IF (FREQGRP) THEN
         WRITE (LP,"(I4,A7,2(F9.6),I5,'-',A4,1X,4(1X,F15.10))")  JGR,&
         &NAMEGR,FREQSTA,FREQFIN,NSTA,LINE,DAM,FREQ

      ELSE
         WRITE (LP,"(I4,A7,1X,I4,'-',A4,1X,4(1X,F15.10))")&
         &JGR,NAMEGR,NSTA,LINE,DAM,FREQ

      END IF
   else
      IF (FREQGRP) THEN
         WRITE (LP,"(I4,A7,2(F9.6),I5,'-',A4,1X,4(1X,F15.10))")  JGR,&
         &NAMEGR,FREQSTA,FREQFIN,NSTA,LINE,DAM,FREQ,AMPLFAC,FAZSHIFT

      ELSE
         WRITE (LP,"(I4,A7,1X,I4,'-',A4,1X,4(1X,F15.10))")&
         &JGR,NAMEGR,NSTA,LINE,DAM,FREQ,AMPLFAC,FAZSHIFT
      endif
   endif
   RETURN
END

SUBROUTINE NAMENUMR (NAME,NUMR)
!     ===================  ---> <--- ->
!     INPUT:
! NAME - Wave name
!     OUTPUT:
!  NUM - Tamura's number of a wave

   CHARACTER(4) :: NAME,  NAM(34)
   INTEGER(2) :: NUMR
   INTEGER(4) :: NUM(34), J, N=34, L4=4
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
   IF (.NOT.FOUND) THEN
      NUMR = 0
      CALL RAISE ('Invalid wave name '//trim(NAME)//' in the ocean loading', 3)
      RETURN
   END IF
   NUMR  = NUM(J)
   RETURN
END

end module wave_groups
