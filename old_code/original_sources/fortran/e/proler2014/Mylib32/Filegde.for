      SUBROUTINE FILEGDE (FILNAM,GDE,STANDPATH,SUBDIR,
*     ==================  -------------------------->
     1                    FULLPATH,LENPATH,FULLNAME,NAJDEN)
*                         ---------------> <--------------
* Searching a File FILNAM (DOS shortname with point and extension)
* in folders when GDE(IGDE)=.TRUE. sequentially till first detection:
*  (1) In current folder (FULLPATH(1:LENPATH)\FILNAM)
*  (2) Standard folder   (STANDPATH\FILNAM)
*  (3) Where the program was taken from (FROMPROG\FILNAM)
*  (4) Under folder (3)  (FROMPROG\SUBDIR\FILNAM)
*          At return:
*   NAJDEN = 1,2,3 or 4 where the file was najden firstly, =0 if nowhere
* FULLNAME = Full path and Name firstly found in above folders

      USE MSFLIB
      Implicit none
      INTEGER*2     k0/0/, NS, NSTAND, JPOPIT, LIMPOPIT/6/, M
      INTEGER*4     LENPATH, NAJDEN,  IDUMMY4
      CHARACTER*260 FULLNAME, FULLPATH
      CHARACTER*(*) FILNAM
      CHARACTER*(*) SUBDIR
      CHARACTER*24  PRGNAM
      CHARACTER*(*) STANDPATH
      CHARACTER*1   SLASH/'\'/
      LOGICAL*4     GDE(4), EXIS

      NAJDEN = 0
      DO JPOPIT=1,LIMPOPIT
*          1. In CURRENT folder:
*             ~~~~~~~~~~~~~~~~~
        IF (GDE(1)) THEN
          FULLNAME = FULLPATH(1:LENPATH)//FILNAM
          INQUIRE (FILE=FULLNAME,EXIST=EXIS)
*         -------
          IF (EXIS)  NAJDEN = 1
        END IF
*                                     write (*,*) 'najden',najden
*             write (*,*)  '  1|',fullname(1:lenpath+12),lenpath

*          2. In a standard place:
*             ~~~~~~~~~~~~~~~~~~~
        IF (NAJDEN.EQ.0.AND.GDE(2)) THEN
          NSTAND   = len_trim (STANDPATH)
          FULLNAME = STANDPATH(1:NSTAND)//FILNAM
          INQUIRE (FILE=FULLNAME,EXIST=EXIS)
*         -------
          IF (EXIS)  NAJDEN = 2
*             write (*,*)  '  2|',fullname(1:nstand+12),nstand
        END IF

*          3. Where the PROGRAM was taken from:
*             ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        IF (NAJDEN.EQ.0.AND.(GDE(3).OR.GDE(4))) THEN
          FULLNAME = ' '
          call getarg (k0,FULLNAME,NS)          ! Full path to a program
*             write (*,*)  'Getarg fullname=',fullname
          IF (index(FULLNAME,'\').GT.0.OR.index(FULLNAME,':').GT.0) THEN
            M = index(FULLNAME,'\',.TRUE.)
            IF (M.LE.0)  M = index (FULLNAME,':',.TRUE.)     ! Back=.true.
          END IF
          PRGNAM  = FULLNAME(M+1:)
          FULLNAME(M+1:) = FILNAM
          INQUIRE (FILE=FULLNAME,EXIST=EXIS)
*              write (*,*)  '  3|',fullname(1:m+12),m
          IF (EXIS) THEN
            NAJDEN  = 3
          ELSE IF (GDE(4)) THEN

*          4. Folder Under that Where the PROGRAM was taken from:
*             ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            FULLNAME(M+1:) = SUBDIR
            M = len_trim (FULLNAME)
            FULLNAME(M+1:) = SLASH//FILNAM
            INQUIRE (FILE=FULLNAME,EXIST=EXIS)
            IF (EXIS)  NAJDEN = 4
*             write (*,*)  '  4|',fullname(1:m+13),m+1
          END IF
        END IF

*                                     write (*,*) 'NAJDEN',najden
        IF (NAJDEN.GT.0) EXIT

        FULLNAME = ' '
        IF (GDE(1))  FULLNAME ='   Current,'
        IF (GDE(2)) THEN
          M = len_trim (FULLNAME)
          FULLNAME(M+6:) = STANDPATH(1:NSTAND)
          M = len_trim (FULLNAME)
          FULLNAME(M+1:) = ','
        END IF
        IF (GDE(3)) THEN
          M = len_trim (FULLNAME)
          FULLNAME(M+6:) = 'Where Program '//PRGNAM
          M = len_trim (FULLNAME)
          FULLNAME(M+1:) = ','
        END IF
        IF (GDE(4)) THEN
          M = len_trim (FULLNAME)
          FULLNAME(M+6:) = 'Its Subfolder \'//SUBDIR
        END IF
        M  = len_trim(FILNAM)
        NS = len_trim(FULLNAME)
**        IDUMMY4 = messageboxqq (FULLNAME(1:NS)//".       CHOOSE:"//
**     1         " Copy the file to one of these folders and click YES,"//
**     2         "    or click  NO = Try to Continue without the file."C,
**     3         "FILE  "//FILNAM(1:M)//"  MISSING  IN  FOLDERS:"C,
**     4          MB$YESNOCANCEL.OR.MB$DEFBUTTON2.OR.MB$ICONEXCLAMATION)
**        IF (IDUMMY4.EQ.MB$IDNO)  EXIT
**        IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
*                                           --------
**        WRITE (*,*) ' '
      END DO
      RETURN
      END
