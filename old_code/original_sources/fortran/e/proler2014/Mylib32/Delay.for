      SUBROUTINE DELAY (INTERV,KEY)
*     ================
* Delay in computation for ABS(INTERV), in 0.01 s
* No messages when INTERV < 0  !!!

                    !!!! NOTE !!!
* This subroutine does not work properly under QUICKWIN due to 
* there is no keyboard buffer and PEEKCHARQQ does not work.
 
      Implicit none
      INTEGER*2  KEY,  RDKEY, IHOUR, IMIN, ISEC, IST
      INTEGER*4  INTERV,  MOMOUT, MOM, INT_ABS
      LOGICAL*4  PRESSED, PEEKCHARQQ

**      CALL CLEAKBD ()
*          -------
      KEY = 13

      INT_ABS = abs (INTERV)*100
      IF (INTERV.GT.0)
     1    WRITE (*,"(50X,'to be continued in', I4,' s')")  INT_ABS/100

      call gettim (IHOUR,IMIN,ISEC,IST)
*          ------
      MOMOUT = IHOUR*360000 + IMIN*6000 + ISEC*100 + IST + INT_ABS
*                                   open  (66,file='debug.txt')
*                                   write (66,*) ' '
*                                   write (66,*) momout,'   momout'
*                                   write (66,*) ' '
      MOM     = 0
      PRESSED = .FALSE.
      
      DO  WHILE (.NOT.PRESSED.AND.MOM.LT.MOMOUT)
**        call gettim (IHOUR,IMIN,ISEC,IST)
*            ------
*       call sleepqq (100)
        MOM = IHOUR*360000 + IMIN*6000 + ISEC*100 + IST
*       IF (MOMOUT-MOM.GT.8640 000)  MOMOUT = MOMOUT - 8640 000 ! any key is enough
*       IF (MOM.GT.MOMOUT)  EXIT
        PRESSED = peekcharqq()
*                                  write (66,*) MOM,'   ldummy=',ldummy
*                                  write (66,*) 'key',key
*                                  stop 'peekcharqq OK'
      END DO
      IF (PRESSED)  KEY = RDKEY()
*                         -----
**      CALL CLEAKBD ()
*          -------
      RETURN
      END
