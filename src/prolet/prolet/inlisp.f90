SUBROUTINE INLISP (FILNAM,IYC,NW,AMPLW,AMPLW1,FREQW,BODYW,FAZSM,&
NGR,NAMEGR,AMPFACTOR,FAZSHIFT,N1,N2,&
fazshift1,NWOCN,NAMEWAV,AMPOCN,FAZOCN,NUMROCN,&
CUNIT,MGRW,MOUT,LP,HSM,mp,ioss,mgr,AMPFACTOROC,FAZSHIFTOC,kodsm)
!*     4                   CUNIT,MGRW,MOUT,LP,HSM)
! NGR     - Number of wave groups
! AMPFACTOR - Delta-factors
! FAZSHIFT  - Phase shifts
! N1,N2     - Order numbers "From'-"To"
! NWOCN   - Number of waves to compute OCL effect
! NAMEWAV -   Names waves
! AMPOCN  -   Amplitudes
! FAZOCN  -   Phase shifts
! NUMROCN -   Order numbers
   IMPLICIT NONE
   integer(1) :: kodsm
   INTEGER(4) ::  NW, NGR, NWOCN, mp, mgr, MGRW, MOUT, LP,  JGR=1, IW, JL=1, IERR, LMIN1=-1
   INTEGER(2) :: IYC, N1(NGR), N2(NGR), NUMROCN(NWOCN), NTXT,&
   NLST, NT1=1, NT2=1200, ioss,IFH=18, IROW=5, ICOL=1, ISTRIPTAMU(4,3)
   REAL(8) :: AMPFACTOR(NGR), FAZSHIFT(NGR),AMPFACJ, FAZJ,FAZSHIFT1(NGR),&
   AMPOCN(NWOCN), FAZOCN(NWOCN),AMPFACTOROC(NGR),FAZSHIFTOC(NGR),DAM(1), BOD(1),&        ! Ngr
!                   DAM and BOD are need only for interface to MAINWAVE
!                   (ETERNA uses them as arrays)
   AMPLW1(NW),AMPLW(NW), FREQW(NW), BODYW(NW),FAZSM(NW),HSM(NW),&
   FREQSTA, FREQFIN, RADIAN=57.295779513082320d0
   real(8), allocatable, dimension(:) :: FREQ
   CHARACTER(1) :: RIGID
   CHARACTER(5) :: CHEOF
   CHARACTER(8) :: CUNIT
   CHARACTER(*) :: FILNAM
   CHARACTER(6)  NAMEGR(NGR), NAMEWAV(NWOCN)
   CHARACTER(60), allocatable, dimension(:) :: TXTGR                       ! Ngr
   CHARACTER(64), allocatable, dimension(:) :: LIST                       ! Ngr+NwOCN+3
   LOGICAL(4) :: FREQLI       ! Nw
   logical(4), allocatable, dimension(:) :: TAKEN
   CHARACTER(80) :: LINE, LINE1
   DATA          ISTRIPTAMU/1, 6,3,0,  8,17,10,12, 19,64,21,0/
! LIST(2) = 'NAME    from-to   from-to     FACTOR    SHIFT '
!            123456789 123456789 123456789 123456789 1234
!            .MM... 1038-1090  020-046     1.16000 -180.000
   RIGID='R'
   CHEOF='-EOF-'
   LINE=' '
   LINE1=' '
   FREQLI=.TRUE.
   NTXT = NGR  + NWOCN
   NLST = NTXT + 4
   ALLOCATE(TXTGR(NTXT), TAKEN(NW), FREQ(NGR), LIST(NLST), STAT=IERR)
!     """"""""
   ! IF (IERR.NE.0)  CALL STOPMEMO ()
!                          --------
   AMPFACTOR = 1.d0         ! alltogether
   FAZSHIFT  = 0.d0         ! alltogether
   fazshift1=0.d0
   TXTGR(1)  = 'TOTAL     1 1200    1 505    1.0000    0.0000'

!|NAME    NT1  NT2  NC1 NC2    DELTA      FAZE
!|Q1      282  424  129 193   1.0000     0.000
!|O1      425  482  194 219   1.0000     0.000
!|123456789 123456789 123456789 123456789 123456
!*      IF (NWOCN.GT.0) THEN
   REWIND (MGRW)
!       ------

   DO  WHILE (LINE(1:4).NE.'C***'.AND.LINE(1:4).NE.'С***')   ! lat/rus
      READ (MGRW,"(A4)")  LINE


!*          IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
!                               --------
   END DO
   READ (MGRW,"(A)",IOSTAT=IERR)
!*      END IF

!                             BODY
!                          ~~~~~~~~~~



   DO JGR=1,NGR
      READ (MGRW,"(A60)",IOSTAT=IERR)  TXTGR(JGR)
      LINE1=TXTGR(JGR)
      READ(LINE1(36:42),'(F10.6)') HSM(JGR)

!                          write (*,*) jgr,'|',txtgr(jgr)
      IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
!                             --------
   END DO

   NT1 = -1
   WRITE (MOUT,"(I5)") NGR
   WRITE (MOUT,"(A60)") (TXTGR(JGR),JGR=1,NGR)
   WRITE (LP,  "(A60)") (TXTGR(JGR),JGR=1,NGR)

   WRITE (LP,  *) ' '
   WRITE (MOUT,*) ' '
!             write (*,"(a60)")  (txtgr(jgr),jgr=1,ngr)

!*      call settextposition (IROW,ICOL,CURPOS)
   LIST(1) = 'GROUP    TAMURA    AMPLIT.   PHASE'
   LIST(2) = 'NAME    from-to    FACTOR    SHIFT'
!                123456789 123456789 123456789 12345
!                .MM... 1038-1090  1.16000 -180.000

   IYC = 100
!*      CALL CLEADOWN (IYC)
!          --------
   ICOL = 1
   IROW = 7
   ! call settextposition (IROW,ICOL,CURPOS)

   IF (NGR.EQ.0) THEN
      NGR = 1
      NAMEGR(1)    = 'TOTAL'
      AMPFACTOR(1) = 1.16
      FAZSHIFT(1)  = 0.0
   END IF

   if (kodsm==0) then
      DO  JGR=1,NGR
         LINE=TXTGR(JGR)
         CALL FREQNUMBR (FILNAM,JL,TXTGR(JGR),NW,FREQW,JGR,&
!            ---------  -------------------------------->
         &AMPFACJ,FAZJ,NAMEGR(JGR),&
!                       <-----------------------
         &FREQSTA,FREQFIN,N1(JGR),N2(JGR),LP)
!                       <------------------------------ ->
         NT1 = N1(JGR)
         NT2 = N2(JGR)
!                                       write (*,*) jgr,n1(jgr),n2(jgr)
         AMPFACTOR(JGR) = AMPFACJ
         FAZSHIFT(JGR)  = FAZJ
         FAZSM(JGR)=FREQSTA
         AMPFACTOROC(JGR) = AMPFACJ
         FAZSHIFTOC(JGR)  = FAZJ

! SEARCH for RIGID Earth tide amplitude DAM, frequency FREQ
!        of the main wave in the group
! CHECK of an OVERLAP
         TAKEN = .FALSE.      ! All together
         CALL MAINWAVE (NW,AMPLW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,CUNIT,&
!            --------  ------------------------------------->
         &JGR,NAMEGR(JGR),AMPFACTOR(JGR),FAZSHIFT(JGR),&
!                      ------------------------------------------->
         &FREQLI,FREQSTA,FREQFIN,N1(JGR),N2(JGR),&
!                      ------------------------------------->
         &DAM(1),FREQ(JGR),BOD(1),LINE,LP,mp, IOSS,kodsm,mgr)
!*     3                 DAM(1),FREQ(JGR),BOD(1),LINE,LP)

!                      <---------------------- ------>
         WRITE (LIST(JGR+2),"(A7,I5,'-',I4,F9.5,F10.4)")&
         &NAMEGR(JGR),NT1,NT2,AMPFACTOROC(JGR),FAZSHIFTOC(JGR)
         LIST(JGR+2)(14:17) = adjustl(LIST(JGR+2)(14:17))
         IF (NT1.EQ.-1)  LIST (JGR+2)(8:17)  = ' '     ! blank field TAMU
         FAZSHIFTOC(JGR)  = FAZSHIFTOC(JGR) / RADIAN
      END DO
      ! CALL WRGSTRIP (NGR+2,LIST,L64,IYC,IFH,ISTRIPTAMU,L100)
!          --------
   else
      DO  JGR=1,NGR
         LINE=TXTGR(JGR)
         CALL FREQNUMBR (FILNAM,JL,TXTGR(JGR),NW,FREQW,JGR,&
!            ---------  -------------------------------->
         &AMPFACJ,FAZJ,NAMEGR(JGR),&
!                       <-----------------------
         &FREQSTA,FREQFIN,N1(JGR),N2(JGR),LP)
!                       <------------------------------ ->
         NT1 = N1(JGR)
         NT2 = N2(JGR)
!                                       write (*,*) jgr,n1(jgr),n2(jgr)
         AMPFACTOR(JGR) = AMPFACJ
         FAZSHIFT(JGR)  = FAZJ
         FAZSM(JGR)=FREQSTA
         FAZSHIFT1(JGR)  = FAZJ

! SEARCH for RIGID Earth tide amplitude DAM, frequency FREQ
!        of the main wave in the group
! CHECK of an OVERLAP
         TAKEN = .FALSE.      ! All together

         CALL MAINWAVE (NW,AMPLW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,CUNIT,&
!            --------  ------------------------------------->
         &JGR,NAMEGR(JGR),AMPFACTOR(JGR),FAZSHIFT(JGR),&
!                      ------------------------------------------->
         &FREQLI,FREQSTA,FREQFIN,N1(JGR),N2(JGR),&
!                      ------------------------------------->
         &DAM(1),FREQ(JGR),BOD(1),LINE,LP,mp, IOSS,kodsm,mgr)
!                      <---------------------- ------>
         WRITE (LIST(JGR+2),"(A7,I5,'-',I4,F9.5,F10.4)")&
         &NAMEGR(JGR),NT1,NT2,AMPFACTOR(JGR),FAZSHIFT(JGR)
         LIST(JGR+2)(14:17) = adjustl(LIST(JGR+2)(14:17))
         IF (NT1.EQ.-1)  LIST (JGR+2)(8:17)  = ' '     ! blank field TAMU
         FAZSHIFT(JGR)  = FAZSHIFT(JGR) / RADIAN
      END DO
      ! CALL WRGSTRIP (NGR+2,LIST,L64,IYC,IFH,ISTRIPTAMU,L100)
!          --------
   endif
!                             OCEAN
!                          ~~~~~~~~~~~
   IF (NWOCN.GT.0) THEN
      LINE = ' '
      DO
         READ  (MGRW,"(A70)",IOSTAT=IERR)  LINE
         IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
!                               --------
         IF (LINE(1:4).EQ.'C***'.OR.LINE(1:4).EQ.'С***')  EXIT  ! lat/rus
         WRITE (MOUT,"(A70)",IOSTAT=IERR)  LINE
      END DO
      READ (MGRW,"(A)",IOSTAT=IERR)
      WRITE (MOUT,"(I5)")  NWOCN

      LIST(NGR+3) = ' '
      LIST(NGR+4) = ' OCEAN'
      IYC = IYC + IFH*(NGR+2)

      DO  IW=1,NWOCN
         READ  (MGRW,"(A11,2F10.6)")  LINE,AMPOCN(IW),FAZOCN(IW)

         WRITE (MOUT,"(A11,2F12.6)")  LINE,AMPOCN(IW),FAZOCN(IW)
         LINE = adjustl(LINE)
         NAMEWAV(IW) = LINE(1:4)

!                write (lp,*) jgr,'|',namegr(jgr),'|',ampfacj,fazj
         CALL NAMENUMR (NAMEWAV(IW),NUMROCN(IW),LP)
!              --------
!                write(lp,*) jgr,' |',namegr(jgr),'| nt1-nt2',nt1,nt2
         WRITE (LIST(IW+NGR+4),"(A7,I7,3X,F9.5,F10.4)")&
         &NAMEWAV(IW),NUMROCN(IW),AMPOCN(IW),FAZOCN(IW)
         FAZOCN(IW)  = FAZOCN(IW) / RADIAN
         ! CALL WRGSTRIP (IW+2,LIST(NGR+3),L64,IYC,IFH,ISTRIPTAMU,L100)
!              --------
      END DO
   END IF

!*      IDUMMY4 = messageboxqq ('Tidal parameters OK?'C, ' 'C,
!*     1          MB$OKCANCEL.OR.MB$DEFBUTTON1)
!*      IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
!                                       --------
   DEALLOCATE (LIST, FREQ, TAKEN, TXTGR, STAT=IERR)
!     """"""""""
!      CLOSE (MGRW)
!     -----
   RETURN
END