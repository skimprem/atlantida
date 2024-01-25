      SUBROUTINE OPFILE (IUNIT,FILNAM,EXT,VOPROS,ATTRIB,RDWR,LREC,
*     =================  ----> <--------> ---------------------->
     1                   FULLPATH,LENPATH)
*                        <---------------
* Opening file with BROWSE dialiog box
*  My comments:
* 1. For this browser proper functioning line must not contain blanks:
*    blanks at the end implies some dirt in the bottom of window,
*    a blank after extension like to '*.EX' prevents to show files of this type,
* 2. I could not manage to introduce HELP to this browser
*    (about file to be opened).

* Input:
*    IUNIT - Reference Number of a file to be opened
*   FILNAM - Short File name proposed
*      EXT - Extantion
*   VOPROS - Text (comment) (for example, "INPUT: Poins Coordinares")
*   ATTRIB = ["FORM", "UNFORM", "BINARY"]   for OPEN (... FORM='UNFORMATTED')
*     RDWR = ["READ", "WRITE", "RDWR"] for OPEN (... ACTION='readwrite')
*     LREC = [0, N] Leng of Record: N>0 for DIRECT ACCESS
*           OPEN (... File=FULLPATH(1:LENPATH)//FILNAM... )
* FULLPATH - Full Path to the File    (for use in future)
*  LENPATH - Length of FULLPATH without short name FILNAM

* Output:
*   FILNAM - Short File name proposed (can be modified)
*      EXT - Extantion                (can be modified)
* FULLPATH - Full Path to the File    (for use in future)
*  LENPATH - Length of FULLPATH without short name FILNAM

      USE MSFLIB
      Implicit none
      TYPE (file$info) INFO
      INTEGER*4     IUNIT, LREC, LENPATH,
     1              LR, LROLD, LENBLK/12288/, LENGTH, HANDLE, IDUMMY4,
     2              L, IERR/-999/, L0/0/, L5/5/, L6/6/, L42/42/
*    3              , C0/#000000/, C15/#FFFFFF/
      INTEGER*2     J, JJ, JPOPIT, LIMPOPIT/6/
      CHARACTER*(*) EXT
      CHARACTER*5   RDWR, WRI/'WRITE'/  !-> RDWR='READ ','WRITE','RW   '
      CHARACTER*6   ATTRIB,  DIRE/'DIRECT'/, APP/'APPEND'/
      CHARACTER*9   ACT                 ! ACTION='READ ','WRITE','READWRITE'
*?    CHARACTER*6   ACCS                ! ACCESS='APPEND'/'DIRECT'/'      '
      CHARACTER*11  FORMA, FRMOLD,      ! ACCOLD,
     1              FORMAF/'FORMATTED'/, FORMAU/'UNFORMATTED'/
      CHARACTER*(*) FILNAM
      CHARACTER*48  FILINI, FILOLD, FNAME12, SUFFIX
      CHARACTER*8   SUFF
      CHARACTER*26  VOPROS
*                   VOPROS may not contain comma, semicolon and adjacent spaces
      CHARACTER*64  DEFAULT
      CHARACTER*37  SAMETIP/'Files of the type (*.EXT),*.EXT'/
*                            123456789 123456789 123456789 1
      CHARACTER*21  ALLFILS/';All Files (*.*),*.*;'/
*                            123456789 123456789 1
*     CHARACTER*52  DRUGIE
*    1     /'Files of the type (*.EXT),*.EXT;All Files (*.*),*.*;'/
*            123456789 123456789 123456789 123456789 123456789 12
*     CHARACTER*26  DIRFIE/' for DIRECT access file'/
      CHARACTER*160 LINE
      CHARACTER*42  STOPEN/'THINK a while,  RESTART please'/,
     2              REC1EN/'Invalid  first  record in file'/
      LOGICAL*4     FIRST/.TRUE./, LDUMMY, TRU/.TRUE./
      CHARACTER*260 FULLPATH
*     INTEGER*2     ISTRIP(4,3)
*     DATA          ISTRIP/1,80,4,0, 0,0,0,0, 0,0,0,0/

*     CHARACTER*6   REPLAR/'Ответь'/
*     CHARACTER*17  NAMERU/'ИМЯ ФАЙЛА будет'/
*     CHARACTER*26  DIRFIR/' - файл прямого доступа'/
*     CHARACTER*38  REPETR/'Неверно для входного файла. Еще раз...'/,
*    1              STOPRU/'**** ПОДУМАЙ и начни снова, пожалуйста'/,
*    2              REC1RU/'Неверная первая запись файла'/
*     SAVE   DIRFIR, STOPRU, REC1RU, DRUGIE, C0, C15
*     SAVE   FIRST, SAMETIP, ALLFILS, FILOLD, LENBLK, LIMPOPIT,
*    1       FORMAF, FORMAU, STOPEN, REC1EN ! DIRFIE,

*     KOD = 0
*     DO  J=1,26
*       SYMBOL(1) = VOPROS(J:J)
*       IF ((KOD.GE.128.AND.KOD.LE.175)
*    1  .OR.(KOD.GE.224.AND.KOD.LE.239)) THEN
*         DIRFIE = DIRFIR
*         REC1EN = REC1RU
*         STOPEN = STOPRU
*         EXIT
*       END IF
*     END DO

*                     write (*,*) 'filnam=',filnam
*                     write (*,*) '   ext=',ext,'   lrec',lrec
*                     write (*,*) '  rdwr=',rdwr
*                     write (*,*) 'attrib=',attrib
*                     write (*,*) 'iunit',iunit
*                     write (*,*) 'fullpath=',fullpath
*                     write (*,*) 'lenpath',lenpath
      IF (FULLPATH.NE.' ')  LDUMMY = changedirqq(FULLPATH(1:LENPATH-1))

      FILNAM = adjustl(FILNAM)
      L = len_trim(FILNAM)
      CALL CAPLET (L,FILNAM)
      CALL CAPLET (L6,ATTRIB)
      CALL CAPLET (L5,RDWR)
      L = len_trim(EXT)
      CALL CAPLET (L,EXT)
*          ------
*                                  write (*,*) '  ext=',ext
      IF (EXT.EQ.' ')    EXT = 'BAK'
      IF (EXT.EQ.'INI')  VOPROS = 'Configuration File :'
      IF (FILNAM.EQ.' ') FILNAM = '$TEMP.BAK'
      JJ = index(FILNAM,'.',TRU)
      IF (JJ.LE.0)  JJ = len_trim(FILNAM) + 1
      FILNAM(JJ:) = '.'

      IF (FIRST) THEN
        FIRST  = .FALSE.
        FILOLD = FILNAM
      END IF
      FILINI = FILNAM

*?    IF (LR.GT.0)  ACCS = 'DIRECR'
      ACT = RDWR
      IF (RDWR.EQ.'RW')  ACT = 'READWRITE'
      FORMA = FORMAF
      IF (ATTRIB.EQ.'UNFORM')  FORMA = FORMAU
      IF (ATTRIB.EQ.'BINARY')  FORMA ='BINARY'
*     IF (LREC.NE.0.AND.ATTRIB.NE.'UNFORM') THEN
*       IDUMMY4 = messageboxqq
*    1           (FORMAF//' is replaced by '//FORMAU//DIRFIE//' 'C,
*    2           'REPLACEMENT'C, MB$OK)
*       FORMA = FORMAU
*     END IF
*
*                                  write (*,*) '  ext=',ext
*                                  write (*,*) ' lrec=',lrec
*                                  write (*,*) ' rdwr=',rdwr
*                                  pause ' '
*     IDUMMY4 = settextcolorrgb (C15)
*     IDUMMY4 = setbkcolorrgb   (C0)

      DO  JPOPIT=1,LIMPOPIT
*     ~~~~~~~~~~~~~~~~~~~~~
*       CLOSE (IUNIT)                            ! this statement spoiled all it could !
*       IF (JPOPIT.GT.1)  CLOSE (IUNIT)
        JJ = len_trim(FULLPATH) - 1
        IF (JJ.GT.1)  LDUMMY = changedirqq (FULLPATH(1:JJ))
        IF (FILNAM.EQ.' ')  FILNAM  = 'NUL.'
        JJ = index(FILNAM(1:45),'.')
        IF (JJ.LE.0)  JJ = len_trim(FILNAM) + 1
        FILNAM(JJ:) = '.'//EXT
        J  = len_trim(FILNAM)
        DEFAULT = ' '//FILNAM(1:J)//','//FILNAM(1:J)//';'
        JJ = len_trim(VOPROS)
        J  = len_trim(DEFAULT)
        L  = len_trim(EXT)
        SAMETIP(22:) = EXT(1:L)//'),*.'//EXT(1:L)
*       SAMETIP(22:24) = EXT
*       SAMETIP(29:31) = EXT
*               if (ext(3:3).eq.' ') drugie(31:) = drugie(32:)
*                          write (6,*) vopros
*                          write (6,*) default
        LINE = VOPROS(1:JJ)//DEFAULT(1:J)//SAMETIP
        J = len_trim(LINE)
        LINE(J+1:) = ALLFILS
        J = len_trim(LINE)         ! для setmessageqq
*                    write (*,*) 'fullpath=',fullpath(1:40)
*                    write (*,*) 'iunit',iunit,'   filnam=',filnam
*                    write (*,*) 'ext=',ext,' forma=',forma,' act=',act
*                    write (*,*) 'line=',line
*                    write (*,*) 'line=',line(1:j)

*                   if (jpopit.EQ.2) then
*                    write (*,*) 'fullpath=',fullpath(1:80),'...'
*                    write (*,*) 'filnam=',filnam,'  ext=',ext
*                    write (*,*) ' JPOPIT=2   lrec=',lrec
*                    write (*,*) ' rdwr=',rdwr
*                    write (*,*) ' jpopit',jpopit
*                    write (*,*) ' '
*                    pause '(OPFILE before OPEN)'
*                   end if
*------------------ OPENING itself --------------------------------
*                                                                 !
        call setmessageqq (LINE(1:J), QWIN$MSG_FILEOPENDLG)       !
        OPEN (UNIT=IUNIT,FILE=' ',ACTION=ACT,FORM=FORMA,          !
*       ----                                                      !
     1        BLOCKSIZE=LENBLK,ACCESS='SEQUENTIAL')      !,IOSTAT=IERR)               !
*                                                                 !
*     IF ... CALL HELP (PRGNAM,L120,L3,L80,ISTRIP)                !
*                 ----                                            !
* -----------------------------------------------------------------
*                        pause 'ZZZZZZZZZZZZZZZZZZZZZZZZZZZZZZ'
* And what have I opened really?
        INQUIRE (UNIT=IUNIT,NAME=FULLPATH,FORM=FRMOLD,ACTION=ACT,
*       -------
     1           IOSTAT=IERR)
*                     write(*,*) 'INQURED: fullpath=',fullpath(1:40)
*                     write(*,*) '=============================='
*                     if (fullpath.eq.' ') cycle
        HANDLE  = FILE$FIRST
        IDUMMY4 = getfileinfoqq (FULLPATH,INFO,HANDLE)
*                               write(*,*) 'idummy4',idummy4
        LENGTH = info.length
        FILNAM = FNAME12 (IUNIT,FULLPATH,LENPATH)
*                -------
*                               write(*,*) 'filnam=',filnam,LENGTH
        IF (FILNAM(1:5).EQ.'QUIT '.OR.FILNAM(1:5).EQ.'QUIT.')  EXIT

        IF (FILNAM.EQ.'%') THEN
          SUFF   = '.'//EXT
          FILNAM = SUFFIX (FILOLD,SUFF)
*                  ------
*                        write (6,*) 'filold filnam %=',filold,filnam
          CLOSE (IUNIT,STATUS='DELETE')
          CYCLE
        END IF

        IF (FILNAM.EQ.'NUL.') THEN
          IF (RDWR.EQ.'READ') THEN
            IDUMMY4 = messageboxqq
     1              ('You cannot read from  NUL-File'C,
     2               'NUL File ?'C, MB$OK.OR.MB$ICONSTOP)
            CYCLE
          END IF
          FILNAM(5:) = char(IUNIT+64)           ! ???
*                   LENBLK = 8192
*                   IF (ATTRIB.EQ.'BINARY')  FORMA  = 'BINARY'
        END IF
*                          write (*,*) 'fullpath=',fullpath
*                          write (*,*) 'filnam=',filnam,'  ext=',ext
*                          write (*,*) 'length',length
*                          pause '------------( OPFILE )-------------'
        IF (LREC.EQ.0) THEN
          IF (RDWR.EQ.'RW')  EXIT
          IF (RDWR.EQ.'READ') THEN
            IF (LENGTH.GE.4.OR.EXT.EQ.'INI') THEN
              REWIND (IUNIT)
              EXIT
            ELSE
              IDUMMY4 = messageboxqq
     1              ('You cannot read from  '//FILNAM//' 'C,
     2               'Empty or New File ?'C, MB$OK.OR.MB$ICONSTOP)
              CYCLE
            END IF
          END IF
          IF (RDWR.EQ.WRI) THEN
            IF (LENGTH.GE.4) THEN
              IDUMMY4 = messageboxqq
     1            ('Overwrite  '//FILNAM//'     ( "No" = Append)'C,
     2             'File Exists'C,
     3              MB$YESNOCANCEL.OR.MB$DEFBUTTON1.OR.MB$ICONQUESTION)
              IF (IDUMMY4.EQ.MB$IDCANCEL)  CYCLE
              IF (IDUMMY4.EQ.MB$IDYES)  EXIT
              CLOSE (IUNIT)
*                        write (*,*) 'file=',FULLPATH(1:LENPATH)//FILNAM
              OPEN  (IUNIT,FILE=FULLPATH(1:LENPATH)//FILNAM,
     1              ACTION=WRI,FORM=FORMA,ACCESS=APP,BLOCKSIZE=LENBLK)
            END IF
            EXIT
          END IF
*                        else
*                          write (*,*) 'Opened file is dir.acc.'
        END IF

        IF (LREC.NE.0) THEN
*             If you open a file using a unit number that is already connected
*             to another file, the open file is first closed, and then the new
*             filename is connected to the unit. No error occurs.
*             You cannot connect a single file to more than one unit at a time.
          LR = iabs(LREC)
          CLOSE (IUNIT)
*         -----
          OPEN (IUNIT,FILE=FILNAM,ACCESS=DIRE,FORM=FORMA,RECL=LR,
*         ----
     1          BLOCKSIZE=LENBLK)
*                        write (*,*) 'lrec.ne.0',lrec
*                        write (*,*) 'act=',act
          IF (ACT.EQ.'READ'.AND.LREC.LT.0) THEN
* Задумано (пере)открывать файл с любой длиной записи, читая ее длину LROLD
* из первой записи. Для этого субрутине OPFILE передавать LREC<0.
            READ (IUNIT)  LROLD
            IF (LROLD.LE.0)  CALL STOP666 (L42,REC1EN,L0)
*                                 -------
            LREC = LROLD
            IF (LR.NE.LROLD) THEN
              CLOSE (IUNIT)
*             -----
              OPEN (IUNIT,FILE=FILNAM,ACCESS=DIRE,FORM=FORMA,RECL=LREC,
*             ----
     1              BLOCKSIZE=LENBLK)
              READ (IUNIT)
            END IF
          END IF
          EXIT
        END IF

        IF (JPOPIT.EQ.LIMPOPIT)  CALL STOP666 (L42,STOPEN,L0)
*                                     -------
      END DO

      IF (FILNAM(:4).EQ.'NUL.')  FILNAM = FILINI
      L = len_trim(FILNAM)
      CALL CAPLET (L,FILNAM)
*          ------
      FILOLD = FILNAM
*       inquire (unit=iunit,form=frmold,action=act,
*       -------
*    1           access=suff,recl=lr,iostat=ierr)
*       write (*,*) '        form=',frmold
*       write (*,*) '        action=',act
*       write (*,*) '        access=',suff
*       write (*,*) '        lrecl=',lr
*       pause 'pause'
      RETURN
      END
