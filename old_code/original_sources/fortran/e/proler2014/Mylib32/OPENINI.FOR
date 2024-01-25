      SUBROUTINE OPENINI (FILINI,ARGUM,NSYM,
*     ==================
     1                    TITUL,LINE,ICWR1,ICWR2,NTEXT,TEXT,
     2                    IYC,IFH,FULLPATH,LENPATH,VOPROS,KANAL)
      USE DFLIB
      Implicit none
      INTEGER*2     NSYM, IYC, IFH, JSYM/1/
      INTEGER*4     ICWR1, ICWR2, NTEXT, LENPATH, KANAL,  L0/0/
      CHARACTER*3   EXT/'INI'/
      CHARACTER*5   RDWR/'RW'/
      CHARACTER*6   FORMAF/'FORM'/
      CHARACTER*48  FILINI, ARGUM,  FNAME12
      CHARACTER*260 FULLPATH
      CHARACTER*26  VOPROS
      CHARACTER*32  TITUL
      CHARACTER*78  LINE, TEXT(NTEXT)

      CALL BEGINTIT (TITUL,LINE,ICWR1,ICWR2,NTEXT,TEXT,IYC,IFH,ARGUM)
*          --------
      call getarg (JSYM,ARGUM,NSYM)

      CALL OPFILE (KANAL,FILINI,EXT,VOPROS,FORMAF,RDWR,L0,
*          ------
     1             FULLPATH,LENPATH)
      FILINI = FNAME12 (KANAL,FULLPATH,LENPATH)
*              -------
*                             write (*,*) 'fullpath=',fullpath(1:40)
*                             write (*,*) '  filini=',filini,' ',ext
      RETURN
      END
