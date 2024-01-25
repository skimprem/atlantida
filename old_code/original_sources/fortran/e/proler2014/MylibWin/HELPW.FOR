      SUBROUTINE HELP (NAMEIN,JHELP)
*     ===============  ----------->
* JHELP  - ����� HELP� �� 1 �� 99, �����-�� ����� ������ #NN, ������ ����� �����.
* NAMEIN - ��� HELP�.

* 1.
* �������� ���� NAMEIN.chm �� ����� � ��������� ����.

* � ����� � ��� �� ��������� PRGNAM.EXE ����� ���������� ��������� HELP��.
* ���� � HELP�� ����� �������� PRGNAM-NN.chm (��� � ����������� mht)
* � ���������� � ������� �������
*           HH ���_�����_�_������_�����
* ��� HELP� � ��������� PRGNAM ������ ������� � ����� �������� PRGNAM Help,
* ����������� � �����, ������ ������� ��������� PRGNAM.
* ���������� HELP�, ������� ����� ��� ������ ��������, ������������� �������
* � ����� �������� COMMON Files ���� �� ������, ��� � PRGNAM Help.

* � ������������� ���� ��������� ����� ���������� PRGNAM.EXE ������� �� �����
* "c:\Program Files\Bin\Selena\".

* ��������� HELP ���������� ��� ���������� ��������� PRGNAM � ������ ����,
* ������ ��� �������.

* �� ���� ������� ������� ��������� ���� ���� � ����������� .chm, �, ���� ���
* ���, �� ��������� ����� ���� �� ����� � ����������� .mht.

* ���� ������ ������ NAMEIN, ��������� ���� ������� ���� � �������� PRGNAM HELP.
* "c:\Program Files\Bin\Selena\PRGNAM HELP\PRGNAM-NN.mht".

* ���� ������ �������� NAMEIN, �� ��������� ���� � ��� �� �������� ����
* NAMEIN-NN.chm, ��������:
* "c:\Program Files\Bin\Selena\PRGNAM-HLP\NAMEIN-NN.chm").

* ����� ����� �������� HELP "�����" ���������, ��� ������ ����� ������ ��� ����
* ���������, ��������� ��� �������� "&".
* ��������, ���� ������ NAMEIN='&MARI' � JHELP=3, �� ��� ����� ���������
* �� ����� SELENA ������� ����
* "c:\Program Files\Bin\Selena\MARI HELP\MARI-03.chm".

* �� ���� �������, ���� ����� ����� JHELP �������, ��������� ���� ����
* ��� ��������� "-NN".
* ��������, ���� JHELP=0, �� ����� ���� "...Selena\MARI HELP\MARI.chm". 

* � ������, ���� ������� ���� ����������� � ��������� ��������, ���������
* ��������� ��� ����� � �������� COMMON FILES.
* ��������, ���� ������ NAMEIN='�OORDINS' � JHELP=0, � �� ������ ����
* "...Selena\MARI HELP\�OORDINS.chm", ��������� ����� ������ ����
* "...Selena\COMMON FILES\�OORDINS.chm".

* 2.
* ���� ���������� ���� ASCII (� ��� �� ���� ���������) � ��������� ���,
* ����� JHELP ������ ����. ���������� �������� JHELP - �������� �����
* ������������ �����. � ���������� ��������� ������������ JHELP=0 ��� �������,
* ��� ������ ���� ������ � ������. � ���� ������ �������� NAMEIN - ��������
* ��� � ������������ ����������� �� 6 �������� (��������, COORDINS.LST ���
* MASCOR.FES02).

      USE MSFLIB
*     USE DFPORT      ! need for SYSTEM,   no need for SYSTEMQQ
      Implicit none
      INTEGER*2     ILFCR/#0D 0A/, IDUMMY2    ! ILFCR �������� � ����� ������
      INTEGER*4     JHELP,  LFP, LPG, IDUMMY4
      CHARACTER*2   LFCR
      CHARACTER*6   EXT
      CHARACTER*4   HLPTAIL, RUNHH/'Hh'/
      CHARACTER*(*) NAMEIN
      CHARACTER*24  PRGNAM
      CHARACTER*48  HLPNAM
      CHARACTER*260 FULLNAME, COMAND
      LOGICAL*4     TRU/.TRUE./, EXIS
      EQUIVALENCE (ILFCR,LFCR)
*                        write (*,*) 'prgnam=',prgnam
*                        write (*,*) 'namein=',namein
*                        write (*,*) ' '
*                        pause 'before DO'
      EXT = 'chm'
      IF (JHELP.LT.0) THEN
        LFP    = index(NAMEIN,'.',TRU)   ! Backward
        EXT    = NAMEIN(LFP+1:)
        NAMEIN = NAMEIN(1:LFP-1)
      END IF

      HLPTAIL = '.'    ! if (JHELP=0)
      IF (JHELP.GT.0)  WRITE (HLPTAIL,"('-',I2.2,'.')")  JHELP

      CALL GETPRGNAM (FULLNAME,PRGNAM,LPG,LFP)
*          ---------
      HLPNAM = NAMEIN

      IF (HLPNAM.EQ.' ')  HLPNAM = PRGNAM
      IF (NAMEIN(1:1).EQ.'&') THEN
        NAMEIN = NAMEIN(2:)
        PRGNAM = NAMEIN
        HLPNAM = NAMEIN
      END IF
      FULLNAME(LFP+1:) = PRGNAM
* PRGNAM - �������� ��� ��������� (� �. �. ����� ������ PRGNAM �� NAMEIN ��� &)
* LPG - ����� ���������� ����� ��������� (��� �� ���������� NAMEIN(2:))
*       ��� ����� � ����������:
      LPG    = len_trim(FULLNAME) - LFP
      HLPNAM = trim(HLPNAM)//HLPTAIL

*                        write (*,*) 'lfp lpg ',lfp,lpg
*                        write (*,*) 'prgnam=',prgnam
*                        write (*,*) 'hlpnam=',hlpnam
*                        write (*,*) ' '
*                        pause 'before DO'
*     DO  J=1,1
        FULLNAME(LFP+1:) = PRGNAM(1:LPG)//' Help\'//trim(HLPNAM)//EXT
        INQUIRE (FILE=FULLNAME,EXIST=EXIS)
*                        write (*,*)  '1 fullname=',fullname
*                        write (*,*)  '      exis=',exis
        IF (.NOT.EXIS) THEN
          FULLNAME(LFP+1:) = 'COMMON Files\'//trim(HLPNAM)//EXT
          INQUIRE (FILE=FULLNAME,EXIST=EXIS)
*                        write (*,*)  '2 fullname=',fullname
*                        write (*,*)  '      exis=',exis
        END IF

        IF (EXIS) THEN

* ���� ���� ������, ��
*     JHELP=0 ��� JHELP>0 ... ������ ��� �� �����
*     JHELP<0             ... ������� ���

* ��� �����������: SYSTEM,  SYSTEMQQ,  RUNQQ � ���� ���,
* �� ������ ��� ������� ������ ���� CMD.EXE,
* � ���� ��������� ���� Explorer, �� ���������� "������� ��� ���������"
 
          IF (JHELP.GE.0) THEN
            IDUMMY2  = runqq (RUNHH,FULLNAME)
            IF (IDUMMY2.NE.0)  IDUMMY4 = messageboxqq
     1                (trim(FULLNAME)//' is not opened.'//
     2                ' Communicate to Ernst Boyarsky please'C,
     3                'ERROR'C ,MB$OKCANCEL.OR.MB$DEFBUTTON1)
          ELSE
            LFP = -JHELP
            OPEN (UNIT=LFP,FILE=trim(FULLNAME),ACTION='READ')
	
	
            JHELP = 0
*                   write(*,*) 'fullname',fullname
*                   write(*,*) 'file is opened'
*                   write(*,*) 'lfp',lfp,  '  jhelp',jhelp
*                   write(*,*) ' '
        
            NAMEIN  = trim(HLPNAM)//EXT
            IDUMMY4 = MB$OK
          END IF
        ELSE
          LFP     = index(FULLNAME,'.',TRU)
          COMAND  = FULLNAME(1:LFP)//PRGNAM(1:LPG)//' Help\'//
     1              trim(HLPNAM)//EXT//','//LFCR
          IDUMMY4 = messageboxqq (trim(COMAND)//
     1                            trim(FULLNAME)//'   are not found.'C,
     2                            ' 'C, MB$OKCANCEL.OR.MB$DEFBUTTON1)
        END IF
        IF (IDUMMY4.EQ.MB$IDCANCEL) CALL STOPUSER ()
*                                        --------
*     END DO
      RETURN
      END
