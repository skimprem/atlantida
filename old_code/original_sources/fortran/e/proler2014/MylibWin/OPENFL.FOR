      SUBROUTINE OPENFL (FILNAM,RDWR,FULLPATH,LENPATH,IUNIT)
*     =================
* Opening file directly without Browser
      USE MSFLIB
      Implicit none
      CHARACTER*(*) FILNAM
      CHARACTER*5   RDWR,  WRIAPP/'WRIAP'/
      CHARACTER*260 FULLPATH
      INTEGER*4     LENPATH, IUNIT,  LENBLK/65536/,
     1              DEFBUTT, IDUMMY4, L, L0/0/, L2/2/, L260/260/
      LOGICAL*4     OPENED, EXIS

      L = len_trim(FILNAM)
      OPENED   = .FALSE.
      FULLPATH = FULLPATH(1:LENPATH)//FILNAM
      INQUIRE (FILE=FULLPATH,EXIST=EXIS)
*     -------
*                              write (*,*) 'OPENFL: filnam=',filnam
* 						     write (*,*) ' rdwr=',rdwr,'  exis=',exis
* 						     write (*,*) ' fullpath//fname=',fullpath
*                              write (*,*) ' '
*                              pause ' '
      DEFBUTT = MB$DEFBUTTON1
      IF (RDWR.EQ.WRIAPP) THEN
        RDWR    = 'WRITE'
        DEFBUTT = MB$DEFBUTTON2
      END IF

      IF (EXIS.AND.RDWR.EQ.'WRITE') THEN
        IDUMMY4 = messageboxqq
     1          ('Overwrite  '//FILNAM(1:L)//'     ("No" = Append)'C,
     2           'File Exists'C,
     3            MB$YESNOCANCEL.OR.DEFBUTT.OR.MB$ICONQUESTION)
        IF (IDUMMY4.EQ.MB$IDCANCEL)  call exit (L2)
        IF (IDUMMY4.EQ.MB$IDNO) THEN
          OPEN (IUNIT,FILE=FULLPATH,ACTION='WRITE',BLOCKSIZE=LENBLK,
*         ----
     1          ACCESS='APPEND')
          OPENED = .TRUE.
        END IF
      END IF
      IF (.NOT.EXIS.AND.RDWR.EQ.'READ ') THEN
        IDUMMY4 = messageboxqq
     1      ('File  '//FULLPATH(1:LENPATH)//FILNAM(1:L)//' 'C,
     2       'File does not Exists'C, MB$OK.OR.MB$ICONSTOP)
        call exit (L0)
      END IF
      IF (.NOT.OPENED) THEN
        IF (RDWR.EQ.'RW') THEN
          OPEN (IUNIT,FILE=FULLPATH,ACTION='READWRITE',BLOCKSIZE=LENBLK)
*         ----
        ELSE
*                        write (*,*) 'OPENFL-fullpath=',fullpath
*                        write (*,*) 'iunit=',iunit
*                        write (*,*) 'action=',rdwr
*                        write (*,*) 'blocksize=',lenblk
*                        write (*,*) 'file=',fullpath
          OPEN (IUNIT,FILE=FULLPATH,ACTION=RDWR,BLOCKSIZE=LENBLK)
*         ----
        END IF
      END IF
      CALL CAPLET (L260,FULLPATH)
*          ------
      RETURN
      END
