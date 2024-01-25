SUBROUTINE TIMTILL (INITIM,DLIT,ITIM)
!     ==================  ----------> <---
! Input:  INITIM, IHOUR - Moment "from" (IYER, IMES, IDEN), IHOUR
!         DLIT - Duration, days
! Output: ITIM - IYER, IMES, IDEN, IHOUR
   Implicit none
   INTEGER(4) ::    INITIM(4), ITIM(4),  JD45, IVREM
   REAL(8) ::       DLIT,  TIM
   CHARACTER(21) :: CMOM
   CHARACTER(8) ::  DENMES
   CHARACTER(1) ::  MAGNO
   LOGICAL(4) ::    ERROR

   MAGNO='N'
   
   WRITE (CMOM,"(I4,1X,2I2.2,I3.2,'00')")  INITIM
   CALL CHTIM (CMOM,MAGNO,ERROR,JD45,IVREM,TIM)
!          -----
!     TIM = TIM + DLIT*86400 000.d0
   TIM = TIM + DLIT*86400000.d0
   CALL TIMCH (TIM,MAGNO,CMOM,DENMES)
!          -----
   READ (CMOM,"(I4,2(1X,2I2,I3))")  ITIM    !  Year Month Day Hour
   RETURN
END
