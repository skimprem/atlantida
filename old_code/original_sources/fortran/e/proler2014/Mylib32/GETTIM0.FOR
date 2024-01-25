      FUNCTION GETTIM0 (MODE,TIM,IGOD,CYYYY)
*     ================
* Returns TIM0=TIM at the eve  of New Year (31/12 00:00)
*         TIM0=TIM+1 at the moment when New Year begins
* MODE = 'T' - Any Real*8 moment of this year
*      = 'I' - Integer*4   year
*      = 'C' - Character*4 year
      Implicit none
      REAL*8       TIM, GETTIM0
      CHARACTER*1  MODE, MAGNO/'N'/
      INTEGER*4    IGOD,  JD45, IVREM
      CHARACTER*4  CYYYY
      CHARACTER*21 CMOM
      CHARACTER*8  DENMES
      LOGICAL*4    ERROR

      SELECT CASE (MODE)
      CASE ('T')
        CALL TIMCH (TIM,MAGNO,CMOM,DENMES)
*            -----
      CASE ('I')
        WRITE (CMOM,"(I4)")  IGOD  
      CASE ('C')
        CMOM = CYYYY
      CASE DEFAULT
        STOP 'Trap in GETTIM0'
      END SELECT
      CMOM(5:21) = ' 0101 0000'
*                     write (*,*) 'cmom=',cmom
      CALL CHTIM (CMOM,MAGNO,ERROR,JD45,IVREM,GETTIM0)
*          -----                  <-no need->
      GETTIM0 = GETTIM0 - 86400 000.d0
      RETURN
      END

