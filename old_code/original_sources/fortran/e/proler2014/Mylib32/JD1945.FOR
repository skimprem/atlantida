      SUBROUTINE JD1945 (IY,IM,ID,JD45)
*     =================
* Convertion date (IY full,IM,ID) into Julian day JD45 since 31/12 1945
*   Result        -1 for 30/12 1945
*          0 for 31/12 1945
*          1 for 01/01 1946 etc
      Implicit none
      INTEGER*4 JD45, IY4
      INTEGER*2 IY, IM, ID,  IV, KDM(12)
      DATA      KDM/0,31,59,90,120,151,181,212,243,273,304,334/
*                     write (*,*) ' JD1945 g m d iv', jd45,IY,im,id,iv
      IV  = 0
      IY4 = IY    ! Convert to Integer*4
      IF (mod(IY4,4).EQ.0.AND.IY.NE.1900.AND.IM.GT.2)  IV = 1
      JD45 = IY4 - 1900
      JD45 = (365*JD45 + KDM(IM) + ID + (JD45-1)/4 + IV) - 16801
*                                                46*365.25=16801.50
*                         write (*,*) 'JD1945: jd45',jd45
      RETURN
      END
