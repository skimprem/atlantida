      SUBROUTINE MAKGRF (FILGRF,NFILE,FILNAJ,NTIT,TITLE,
*     =================
     1                   XSTAR,XFINIS,YSTAR,YFINIS,RUNDX,RUNDY,
     2                   IYC,IFH,FULLPATH,LENPATH,GRFNAM,CODE,
     3                   MGRF0,MGRF)
* FILGRF - name of initial GC2-file, then it will be new command file .GRF
*  NFILE - Numbers of functions at graph
* FILNAJ - file names .DAT, from which GRAPHER will take data
*   NTIT - number of lines in caption TITLE
*  TITLE - caption text
*  XSTAR, XFINIS - range X in array "from" - "to"
*  YSTAR, YFINIS - range Y
*  RUNDX, RUNDY  - to what values X and Y at coordinate origin must be rounded
*                  (if RUND is negativ it will be calculated here)
* GRFNAM - Name of standard GRF-file (asd a rule, Program name)
*   CODE - three simbols ???, that are at begin of line portion in standard:
*          ???               curve description
*          ???-X,   ???-Y    axis
*          ???-TXT, ???-LGD  text and legend
*          ???-GRD           grid
* MGRF0, MGRF - reference number of file-standard and new file

      USE MSFLIB
      Implicit none
      TYPE (xycoord) XY
      INTEGER*4     NFILE, NTIT, MINLAB, IERR, NFGRF0, LENPATH,
     1              MGRF, MGRF0,  LGDESX, LGDESY, M, IDUMMY4, 
     2              L0/0/, LMIN1/-1/, L3/3/, C12/#FF/
      REAL*4        XSTAR, XFINIS, YSTAR, YFINIS, RUNDX, RUNDY,
     1              XSTART, YSTART, ROUNDX, ROUNDY, RANGE,
     2              UGLA, SPAC, HAIT, GRIDX, GRIDY, DASHLN
      INTEGER*2     IYC, IFH,  IXC/10/,
     1              JSYM/0/, NSYM, ICOLOR, LENNAM, NF, J, I, LABF
      CHARACTER*3   CODE
      CHARACTER*5   WRI/'WRITE'/, CHERR/'ERROR'/, CHEOF/'-EOF-'/
      CHARACTER*6   SUFGRF/'.grf'/
      CHARACTER*24  GRFNAM
      CHARACTER*(*) FILGRF
      CHARACTER*(*) FILNAJ(NFILE)
      CHARACTER*(*) TITLE(NTIT)
      CHARACTER*48  FILGR0, SUFFIX
*      CHARACTER*128 COPYCMD
      CHARACTER*260 FULLPATH, FULLNAME
      CHARACTER*72  LINE [Allocatable](:)
      LOGICAL*4     ERROR, TRU/.TRUE./  !DUMLOG,
   63 FORMAT (A70)

      CALL CAPLET (L3,CODE)
*          ------
      MINLAB = 3
      ERROR  = .FALSE.
*                   write (*,*) (j,'.',filnaj(j),j=1,nfile)
*                   write (*,*) (j,'.',title(j),j=1,ntit)
*                   write (*,*) 'xstar xfinis',xstar,xfinis
*                   write (*,*) 'Ystar Yfinis',Ystar,Yfinis
*                   write (*,*) 'rundx rundy ',rundx,rundy
*                   write (*,*) 'fullpath=',fullpath, lenpath
*                   write (*,*) 'grfnam=',grfnam
*                   write (*,*) '  code=',code,mgrf0,mgrf
      ALLOCATE (LINE(16), STAT=IERR)
*     """"""""
      IF (IERR.NE.0)  CALL STOPMEMO ()
*                          --------
      LENNAM = len_trim(GRFNAM)
      FILGR0 = GRFNAM(1:LENNAM)//'.GRF'
*                                     write (*,*) '  filgrf=',filgrf
*                                     write (*,*) '  filgr0=',filgr0
*                                     pause ' '
      M = -MGRF0
      CALL HELP (FILGR0,M)
*          ----
      IF (M.EQ.0) THEN
*       IF (NAJDEN.GT.1) THEN
*         call beepqq (3000,300)
*         IDUMMY4 = messageboxqq ("Copy the File to Your folder?"C,
*    1          "File "//FILGR0//' 'C,
*    2          MB$YESNO.OR.MB$DEFBUTTON1.OR.MB$ICONQUESTION)
*         IF (IDUMMY4.EQ.MB$IDYES) THEN
*           LENNAM  = len_trim(FULLNAME)
*           COPYCMD = 'copy '//FULLNAME(1:LENNAM)//' '//
*    1                          FULLPATH(1:LENPATH)//'*.*'
*                                    write (*,*) 'systemqq=',copycmd
*           LENNAM = LENNAM + LENPATH + 4
*                                    write (*,*) 'lennam',lennam
*           DUMLOG   = systemqq (COPYCMD(1:LENNAM))
*                                    write (*,*) 'copy result=',dumlog
*           FULLNAME = FULLPATH(1:LENPATH)//FILGR0
*         END IF
*       END IF

        INQUIRE (UNIT=MGRF0,NAME=FULLNAME)
*       -------
        LENNAM = len_trim(FULLNAME)
*                               write (*,*) 'fullname=',fullname,lennam
        FILGRF = SUFFIX (FILGRF,SUFGRF)
*                ------
        IYC = IYC + IFH
        call moveto (IXC,IYC,xy)
        call outgtext ('GRAPHER  command file:   ')
        IDUMMY4 = setcolorrgb (C12)
        call outgtext (FILGRF)
        IDUMMY4 = setcolorrgb (IDUMMY4)
        IYC = IYC + IFH
        call moveto (IXC,IYC,xy)
        call outgtext ('based on  ')
        call outgtext (FULLNAME(1:LENNAM))
*                                    write (*,*) 'mgrf',mgrf,'...',wri
*                                    write (*,*) 'lenpath',lenpath
*                                    write (*,*) '  fullpath=',fullpath
        CALL OPENFL (FILGRF,WRI,FULLPATH,LENPATH,MGRF)
*            ------
        READ (MGRF0,63,ERR=900,END=850)  LINE(1),LINE(2)

        NF = NFILE
        DO M=1,NFILE
          IF (FILNAJ(M).EQ.'NUL.')  NF = NF - 1
        END DO

        READ  (LINE(2),'(I1)')  NFGRF0
*                                    write (*,*) 'nf nfgrf0',nf,nfgrf0
        IF (NF.GT.NFGRF0) THEN
          call beepqq (3000,500)
          IDUMMY4 = messageboxqq('Too many curves for grh0 file 'C,
     1           'OUT  OF  BOUND'C,
     2            MB$OKCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONEXCLAMATION)
          NF = NFGRF0
        END IF

* Lines 1-2:
        WRITE (LINE(2)(1:1),'(I1)')  NF
        WRITE (MGRF,63)  LINE(1),LINE(2)

* Lines for NFILE files:
        DO  M=1,NFILE
          READ (MGRF0,'(A5)',ERR=900,END=850)  LINE(1)
          IF (CODE.NE.' '.AND.LINE(1)(1:3).NE.CODE)  GO TO 900
          LENNAM = index(FILNAJ(1),'.',TRU) - 1
          READ  (MGRF0,63,ERR=900,END=850) (LINE(J),J=1,6)
          IF (FILNAJ(M).NE.'NUL.') THEN
            WRITE (MGRF,"(A)")  FILNAJ(M)(1:LENNAM)
            WRITE (MGRF,63) (LINE(J),J=1,6)
          END IF
        END DO

        XSTART = XSTAR
        ROUNDX = abs(RUNDX)
        IF (RUNDX.LT.0.) THEN
          RANGE  = XFINIS - XSTART
          DO WHILE (RANGE/ROUNDX.LT.MINLAB)
            ROUNDX = ROUNDX/2.0
            IF (RANGE/ROUNDX.LT.MINLAB)  ROUNDX = ROUNDX/2.5
            IF (RANGE/ROUNDX.LT.MINLAB)  ROUNDX = ROUNDX/2.0
          END DO
        END IF
        LGDESX = 2 - alog10(ROUNDX)
        LGDESX = max0(0,LGDESX)
        IF (ROUNDX.NE.0.) XSTART = int4(XSTART/ROUNDX) * ROUNDX
        IF (XSTAR.LT.0.)  XSTART = XSTART - ROUNDX

        YSTART = YSTAR
        ROUNDY = abs(RUNDY)

        IF (RUNDY.LT.0.) THEN
          RANGE  = YFINIS - YSTART
          DO WHILE (RANGE/ROUNDY.LT.MINLAB)
            ROUNDY = ROUNDY/2.0
            IF (RANGE/ROUNDY.LT.MINLAB)  ROUNDY = ROUNDY/2.5
            IF (RANGE/ROUNDY.LT.MINLAB)  ROUNDY = ROUNDY/2.0
          END DO
        END IF
        LGDESY = 2 - alog10(ROUNDY)
        LGDESY = max0(0,LGDESY)
        IF (ROUNDY.NE.0.) YSTART = int(YSTART/ROUNDY) * ROUNDY
        IF (YSTAR.LT.0.)  YSTART = YSTART - ROUNDY

        DO  J=1,400
          READ (MGRF0,63,ERR=900,END=500) LINE(1)
          IF (LINE(1)(1:5).EQ.(CODE//'-X')) THEN
*0 CODE-X
*1 Origin-x   Origin-y  Axe-length  x or y axis flag
*2 Start-val  End-val   Angle-betw-ax  Scale-type(1-uni,2-log)      Ax-pen
*3 Lab-angle  Tic-space Lab-height     Tic-side(1-auto,2-CW,3-CCW)  Lab-side
*4 Lab-freq   Dec-digit Lab-form(1-fix,2-exp)
*5 Title-pen  Title-x   Title-y        Axis title angle          Title-height
*6 Lab-set    Title-set Text-?(Y,N)
*7 TicLab-dist
            READ  (MGRF0,63,ERR=900,END=850)  LINE(1),LINE(2)
            READ  (MGRF0,*, ERR=900,END=850)  UGLA,SPAC,HAIT,JSYM,NSYM
            READ  (MGRF0,*, ERR=900,END=850)  LABF
            READ  (MGRF0,63,ERR=900,END=850) (LINE(I),I=5,7)
            WRITE (MGRF,343)  CODE,'-X',LINE(1),     XSTART,XFINIS,   ! 0, 1, 2
     1                 UGLA,ROUNDX/5.,HAIT,JSYM,NSYM,  LABF,LGDESX    ! 3, 4
  343       FORMAT (A3,A2/  A70/  G14.5,1X,G14.5,' 9.9e+28 1 1'/
     1                F6.2,1X,G14.5,1X,F5.3,2I3/  I4,1X,I1,' 1')
            WRITE (MGRF,63) (LINE(I),I=5,7)                           ! 5, 6, 7
          END IF
          IF (LINE(1)(1:5).EQ.(CODE//'-Y')) THEN
            READ  (MGRF0,63,ERR=900,END=850)  LINE(1),LINE(2)
            READ  (MGRF0,*, ERR=900,END=850)  UGLA,SPAC,HAIT,JSYM,NSYM
            READ  (MGRF0,*, ERR=900,END=850)  LABF
            READ  (MGRF0,63,ERR=900,END=850) (LINE(I),I=5,7)
            WRITE (MGRF,343)  CODE,'-Y',LINE(1),     YSTART,YFINIS,
     1                  UGLA,ROUNDY/10.,HAIT,JSYM,NSYM,  LABF,LGDESY
            WRITE (MGRF,63) (LINE(I),I=5,7)
          END IF
          IF (LINE(1)(1:7).EQ.(CODE//'-LEG')) THEN
            READ  (MGRF0,63,ERR=900,END=850) (LINE(I),I=1,3)
            READ  (LINE(3),'(BN,I2)')  M
            WRITE (LINE(3),'(I2)')  NFILE
            M = M + 3
            READ (MGRF0,63,ERR=900,END=850) (LINE(I),I=4,M)
            M = NFILE + 3
            WRITE (MGRF,"(A3,'-LEG'/ (A70))")  CODE,(LINE(I),I=1,M)
          END IF
          IF (LINE(1)(1:7).EQ.(CODE//'-GRD')) THEN
            READ (MGRF0,*, ERR=900,END=850)  GRIDX,GRIDY,ICOLOR,DASHLN
            READ (MGRF0,63,ERR=900,END=850)  LINE(2)
            IF (YSTART.LT.0..AND.RUNDY.GT.0)  GRIDY = - YSTART
            WRITE (LINE(1),"(G14.5,1X,G14.5,1X,I2,1X,G14.5)")
     1                       GRIDX,GRIDY,ICOLOR,DASHLN
            WRITE (MGRF,"(A3,'-GRD'/ (A70))")  CODE,LINE(1),LINE(2)
          END IF
          IF (LINE(1)(1:7).EQ.(CODE//'-TXT')) THEN
*           DO  I=1,NTIT
*             NSYM = len(TITLE(I))
*             DO  M=1,NSYM
*               IF (ichar(TITLE(I)(M:M)).EQ.0)  TITLE(I)(M:M) = ' '
*             END DO
*           END DO
            READ  (MGRF0,63,ERR=900,END=850)  LINE(1),LINE(2)
            WRITE (MGRF,"(A3,'-TXT'/ A70/ A70/ I1 / (A))")
     1                   CODE,LINE(1),LINE(2),NTIT,(TITLE(I),I=1,NTIT)
          END IF
        END DO
        ERROR = .TRUE.

  500   CLOSE (MGRF)
*       -----
        IF (ERROR) THEN
          FULLPATH = 'Invalid input file '//FILGRF
          IDUMMY4 = len_trim(FULLPATH) + 12
          CALL STOP666 (IDUMMY4,FULLPATH,L0)
*              -------
        END IF
        CLOSE (MGRF0)
*       -----
      END IF

      DEALLOCATE (LINE, STAT=IERR)
*     """"""""""
      RETURN

  850 CALL STOPREAD (CHEOF,FILGR0,LMIN1)
  900 CALL STOPREAD (CHERR,FILGR0,LMIN1)
      END
