      SUBROUTINE RDMASK (LR,LINEIN,MASK,TEXT,NUMLIN,FILNAM,PRGNAM,NH)
*     =================
* Dialogue Box GETMASK

*     LR - Length of MASK strings
* LINEIN - Line of the file for user's information
*   MASK - MASK by default
*   TEXT - What is mask for? ("MOMENT, VALUE" etc)
* NUMLIN - File line number
* FILNAM - File name that mask is asked for 
* PRGNAM - Program name (if blank call MASKA-help)
*     NH - Portion Number in Help
*        At return:
*   MASK - Ordered MASK

      USE MSFLIB
      USE DIALOGM
      Implicit none
      INCLUDE 'c:\Mylibwin\Getparam\GETPARAM.FD'

      TYPE (dialog) GP
      INTEGER*4     LR, NUMLIN, NH,
     1              NUMHLP, KNOPKA, IDUMMY4, BEEPFR/100/, BEEPDUR/300/
      INTEGER*2     JPOPIT, J
      LOGICAL*4     DUMLOG, BACK/.TRUE./
      CHARACTER(LEN=LR) LINEIN, MASK
      CHARACTER*2   CHNUMLIN
      CHARACTER*(*) PRGNAM
      CHARACTER*(*) FILNAM
      CHARACTER*24  HLPNAM
      CHARACTER*60  TEXT
      CHARACTER*120 OTVET/' '/
*               write (*,*) 'filnam=',filnam
*               write (*,*) 'linein mask'
*               write (*,*)  linein
*               write (*,*)  mask
*               write (*,*) 'lr numlin', lr,numlin
      IF (LR.GT.120)  STOP 'Trap in RDMASK:  LR > 120'
      IF (PRGNAM.NE.' ') THEN
        HLPNAM = PRGNAM
        NUMHLP = NH
      ELSE
        HLPNAM = 'MASKA'
        NUMHLP = 0
      END IF
      WRITE (CHNUMLIN,"(I2)")  NUMLIN

      DO  JPOPIT=1,16
        J = index (MASK,'|')
        IF (J.GT.0)  MASK(J:J) = ' '
*_____________________________________________________________________
*                write (*,*) 'RDMASKW after DO JPOPIT'
*                        D I A L O G
        DUMLOG = dlginit (IDD_GETMASK,GP)
*                write (*,*) 'lr numlin-2', lr,numlin
        IF (.NOT.DUMLOG) THEN
          call outgtext (' - Trap ERROR:  dialog GETMASK not found')
          STOP
        END IF
*                          write (*,*) 'otvet:',otvet
        DUMLOG  = dlgsetchar (GP,IDC_VOPROS,TEXT)
        DUMLOG  = dlgsetchar (GP,IDC_MASKFILE,FILNAM)
        DUMLOG  = dlgsetchar (GP,IDC_NUMLIN,CHNUMLIN)
        DUMLOG  = dlgsetchar (GP,IDC_LINE,LINEIN)
        DUMLOG  = dlgsetchar (GP,IDC_MASK,MASK//'|')
        OTVET   = ' '
        IF (NH.LT.0)  DUMLOG = dlgset (GP,IDC_HELPMASK,.FALSE.)   ! pale "Help"
        KNOPKA  = dlgmodal (GP)
        DUMLOG  = dlggetchar (GP,IDC_MASK,OTVET)
*                                     To modify standard return values KNOPKA
*                                     see SETRETSUB and DLGSETRETURN
        IF (KNOPKA.EQ.1030) THEN
          CALL HELP (HLPNAM,NUMHLP)
*              ----
          MASK = OTVET
          CYCLE
        END IF
        IF (KNOPKA.EQ.2)  CALL STOPUSER ()
*                              --------
        call dlgexit   (GP)
        call dlguninit (GP)
*_____________________________________________________________________

*              write (*,*) 'linein mask otvet'
*              write (*,*)  linein
*              write (*,*)  mask
*              write (*,*)  otvet

        J = index (OTVET,'|',BACK)
        IF (J.GT.0)  OTVET(J:) = ' '
        IF (len_trim(OTVET).GT.LR) THEN
          call beepqq (BEEPFR,BEEPDUR)
          IDUMMY4 = messageboxqq ('MASK line exceeds 78 bytes.'//
     1            ' See initial position of the vertical stop line.'C,
     2             'Too long MASK line'C, MB$OKCANCEL.OR.MB$ICONSTOP)
          IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ( )
*                                           --------
        END IF
        IF (OTVET(1:LR).EQ.MASK)  EXIT
        MASK = OTVET
        IF (index(MASK,'?').GT.0)  EXIT
        J = index (MASK,'YYYY')
        IF (J.GT.0.AND.
     1      (MASK(J+4:J+8).EQ.' MMDD'.OR.MASK(J+4:J+8).EQ.'MMDD '))
     2       MASK(J:J+3) = 'GGGG'
        DO J=1,LR
          IF (OTVET(J:J).EQ.'/') MASK(J:J+12) = ' DD MM HH MM '
          IF (OTVET(J:J).EQ.'\') MASK(J:J+15) = ' DD MM HH MM SS '
          IF (OTVET(J:J).EQ.'=') MASK(J:J+15) = ' YYYY MMDD HHMM '
          IF (OTVET(J:J).EQ.'+') MASK(J:J+18) = ' YYYYMMDD HHMMSS.SS'
        END DO
      END DO

      RETURN
      END
