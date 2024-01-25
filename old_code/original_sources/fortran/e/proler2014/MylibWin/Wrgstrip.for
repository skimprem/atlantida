      SUBROUTINE WRGSTRIP (N,LINE,LENGTH,IYC0,IFH,ISTRIP,KUDA)
*     ===================
* Выводит в активное окно (с номером KUDA) текст LINE(N)
* с заданным разделением на 1-3 вертикальных полосы (согласно массиву ISTRIP)

* ISTRIP определяет моду выдачи:
* Три вертикальных полосы выдаваемого файла, для каждой из которых определено
* С какого байта начинается полоса,
* Каким кончается,
* С какой колонки окна выдавать,
* Каким цветом

*                  |  Portion 1  |  Portion 2  |  Portion 3  |
* TEXT   Col. from | ISTRIP(1,1) | ISTRIP(1,2) | ISTRIP(1,3) |
*             to   | ISTRIP(2,1) | ISTRIP(2,2) | ISTRIP(2,3) |
* SCREEN, X   from | ISTRIP(3,1) | ISTRIP(3,2) | ISTRIP(3,3) |
* COLOR            | ISTRIP(4,1) | ISTRIP(4,2) | ISTRIP(4,3) |
* Place on screen, in pixels IX = X*IFH*2/3
* IF ISTRIP(M.1).eq.0  there are no M-th and following portions
* SCREEN.from = ISTRIP(3,NP)*12
*                   ISTRIP/1,10,3,12, 11,80,16,0,  0,0,0,0/   HELP in GETPARMS
*                   ISTRIP/1,80,4,0,   0,0,0,0,     0,0,0,0/  HELP in RDMASKW
*                   ISTRIP/1, 4,2,0,   5,30,5,2,   31,56,32,12/ in NAMEREJW
*                   ISTRIP/1,28,3,0,  29,36,32,12, 37,70,42,0/  in GMNOTS
      USE MSFLIB
      Implicit none
      INTEGER*4  N, LENGTH, KUDA,  IDUMMY4, KOLOR, L, MYKOLORS
      INTEGER*2  IYC0, IFH, ISTRIP(4,3),  IXC, IYC, M, JL, LS, LF, IWIDE
      CHARACTER(LEN=LENGTH) LINE(N)
      CHARACTER*100 LINOUT
	
      IDUMMY4 = focusqq (KUDA)
      IWIDE   = IFH/1.5 + 0.5
	
      DO  JL=1,N
        DO  M=1,3
          LS  = ISTRIP(1,M)
          LF  = ISTRIP(2,M)
          IXC = ISTRIP(3,M)*IWIDE
          IYC = IYC0 + JL*IFH - IFH/2
          IF (LS.NE.0) THEN
            L     = int4(ISTRIP(4,M))
            KOLOR = MYKOLORS (L)
*                   --------
            IDUMMY4 = setcolorrgb (KOLOR)
            LINOUT = LINE(JL)(LS:LF)
            L = LF - LS + 1
**            IF (L.GT.0)  CALL WRGTXT (IXC,IYC,IFH,L,LINOUT(1:L))
*                             ------
          END IF
        END DO
      END DO

      RETURN
      END
