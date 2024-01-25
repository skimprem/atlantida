      SUBROUTINE GETPARMS (N,ZAGLAV,NAMES,PARMS,EDITLI,COMMENT,
*     =================== --------------> <---> ------------->
     1                     HLPNAM,NH)
*                          -------->
* DIALOG BOX "GETPARAM.RC"
* ~~~~~~~~~~~~~~~~~~~~~~~~
* This program in file GETPAREX.for (29.04.2009) calls HELP that uses Internet EXPLORER

*       N - Number of parameters
*  ZAGLAV - General title of the parameters
*   NAMES - Definitions of parameters
*   PARMS - Parameters by default (i.e. from INI file)
*  EDITLI - May you edit this setting? (if not, box is grey)
* COMMENT - For example "Invalid ... Valid: ..."
*  HLPNAM - Filename for .HLP
*      NH - Portion number in the file HLPNAM.HLP
*           NH<0 :  "HELP"<---.FALSE. (pale)

*        At return:
*   PARMS - Parameters after settings
*           OTVET(0) - Selected string amongst OTVET

      USE MSFLIB
      USE DIALOGM
      Implicit none
      Include 'c:\Mylibwin\Getparam\GETPARAM.FD'

      TYPE (dialog) GP
      TYPE (xycoord) XY
      INTEGER*4     N, NH, J, JPOPIT, LIMPOPIT/12/, KNOPKA, L102/102/
      INTEGER*2     L1, L2, k10/10/, k80/80/
      LOGICAL*4     EDITLI(12), DUMLOG, FALS/.FALSE./
      CHARACTER*(*) HLPNAM
      CHARACTER*192 NAMES, PARMS              ! 1-10 times (Char*16)
      CHARACTER*60  COMMENT
      CHARACTER*40  ZAGLAV

*                        pause 'GETPARMS begins:'
*                        write (*,*) 'n',n
*                        write (*,*) 'zaglav=',zaglav
*                        write (*,*) names(1:n*16)
*                        write (*,*) parms(1:n*16)
*                        write (*,*) 'HLPNAM=',HLPNAM
*                        pause 'GETPARMS'
      DO JPOPIT=1,LIMPOPIT
*       DUMLOG = dlgset (GP,IDCANCEL,.FALSE.)
*       DUMLOG = dlgset (GP,IDC_HELP,.FALSE.)
        DUMLOG = dlginit (IDD_PARAM,GP)
        IF (.NOT.DUMLOG) THEN
          call moveto (k10,k80,xy)
          call outgtext (' - Trap ERROR:  dialog GETPARAM not found')
          STOP
        END IF
        DUMLOG = dlgsetchar  (GP,IDC_TITLE,ZAGLAV)
        DUMLOG = dlgsetchar  (GP,MESSAGE,COMMENT)

*                        write (*,*) 'Before write in Dialog'
        DO J=N,12
          DUMLOG = dlgsetlog  (GP,PARM1,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM2,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM3,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM4,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM5,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM6,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM7,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM8,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM9,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM10,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM11,.FALSE.)
          DUMLOG = dlgsetlog  (GP,PARM12,.FALSE.)
        END DO
*       IF (N.GT.0) THEN
          DO J=1,N
            L2 = J*16
            L1 = L2 - 15
            IF (J.EQ.1) THEN
              DUMLOG = dlgsetchar (GP,NAME1,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM1,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM1,EDITLI(J))
            END IF
            IF (J.EQ.2) THEN
              DUMLOG = dlgsetchar (GP,NAME2,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM2,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM2,EDITLI(J))
            END IF
            IF (J.EQ.3) THEN
              DUMLOG = dlgsetchar (GP,NAME3,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM3,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM3,EDITLI(J))
            END IF
            IF (J.EQ.4) THEN
              DUMLOG = dlgsetchar (GP,NAME4,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM4,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM4,EDITLI(J))
            END IF
            IF (J.EQ.5) THEN
              DUMLOG = dlgsetchar (GP,NAME5,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM5,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM5,EDITLI(J))
            END IF
            IF (J.EQ.6) THEN
              DUMLOG = dlgsetchar (GP,NAME6,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM6,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM6,EDITLI(J))
            END IF
            IF (J.EQ.7) THEN
              DUMLOG = dlgsetchar (GP,NAME7,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM7,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM7,EDITLI(J))
            END IF
            IF (J.EQ.8) THEN
              DUMLOG = dlgsetchar (GP,NAME8,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM8,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM8,EDITLI(J))
            END IF
            IF (J.EQ.9) THEN
              DUMLOG = dlgsetchar (GP,NAME9,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM9,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM9,EDITLI(J))
            END IF
            IF (J.EQ.10) THEN
              DUMLOG = dlgsetchar (GP,NAME10,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM10,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM10,EDITLI(J))
            END IF
            IF (J.EQ.11) THEN
              DUMLOG = dlgsetchar (GP,NAME11,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM11,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM11,EDITLI(J))
            END IF
            IF (J.EQ.12) THEN
              DUMLOG = dlgsetchar (GP,NAME12,NAMES(L1:L2))
              DUMLOG = dlgsetchar (GP,PARM12,PARMS(L1:L2))
              DUMLOG = dlgsetlog  (GP,PARM12,EDITLI(J))
            END IF
          END DO
*       END IF

        IF (NH.LT.0)  DUMLOG = dlgset (GP,IDC_HELP,FALS)   ! pale "Help"

        KNOPKA = dlgmodal (GP)
*                """"""""             To modify standard return values KNOPKA
*                                     see SETRETSUB and DLGSETRETURN
        IF (KNOPKA.EQ.1000)  CALL HELP (HLPNAM,NH)
*                                 ----
        IF (KNOPKA.EQ.2)  CALL STOPUSER ()
*                              --------
*                         write (*,*) 'Before read in Dialog'
*       IF (N.GT.0) THEN
          DO  J=1,N
            L2 = J*16
            L1 = L2 - 15
            IF (J.EQ.1)  DUMLOG = dlggetchar (GP,PARM1,PARMS(L1:L2))
            IF (J.EQ.2)  DUMLOG = dlggetchar (GP,PARM2,PARMS(L1:L2))
            IF (J.EQ.3)  DUMLOG = dlggetchar (GP,PARM3,PARMS(L1:L2))
            IF (J.EQ.4)  DUMLOG = dlggetchar (GP,PARM4,PARMS(L1:L2))
            IF (J.EQ.5)  DUMLOG = dlggetchar (GP,PARM5,PARMS(L1:L2))
            IF (J.EQ.6)  DUMLOG = dlggetchar (GP,PARM6,PARMS(L1:L2))
            IF (J.EQ.7)  DUMLOG = dlggetchar (GP,PARM7,PARMS(L1:L2))
            IF (J.EQ.8)  DUMLOG = dlggetchar (GP,PARM8,PARMS(L1:L2))
            IF (J.EQ.9)  DUMLOG = dlggetchar (GP,PARM9,PARMS(L1:L2))
            IF (J.EQ.10) DUMLOG = dlggetchar (GP,PARM10,PARMS(L1:L2))
            IF (J.EQ.11) DUMLOG = dlggetchar (GP,PARM11,PARMS(L1:L2))
            IF (J.EQ.12) DUMLOG = dlggetchar (GP,PARM12,PARMS(L1:L2))
            PARMS(L1:L2) = adjustl (PARMS(L1:L2))
          END DO
*       END IF

*       IF (NSTROK.GT.0)  DUMLOG = dlgget     (GP,EXISTS,OTVET(0))
        call dlgexit   (GP)
        call dlguninit (GP)
        IF (KNOPKA.EQ.1000)  CYCLE
        call beepqq(200,20)
        EXIT
      END DO
*_____________________________________________________________________
      CLOSE (L102)                    ! Close child-window with HELP
*     -----
      RETURN
      END
