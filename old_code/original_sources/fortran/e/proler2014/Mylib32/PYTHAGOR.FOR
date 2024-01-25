      REAL*8 FUNCTION PYTHAGOR (A,B)
*            =================
* Computes dsqrt(A*A+B*B) without destructive underflow or overflow 
*(From "Numerical Recipies in Fortran", 2d edit., p.62)
      Implicit none
	REAL*8 A, B,  ABSA, ABSB

      ABSA = dabs(A)
      ABSB = dabs(B)
*      IF (ABSA.GT.ABSB) THEN
*        PYTHAGOR = ABSA*dsqrt(1.d0 + (ABSB/ABSA)**2)
*          ELSE
*        IF (ABSB.EQ.0.d0) THEN
*          PYTHAGOR = 0.d0
*          ELSE
*          PYTHAGOR = ABSB*dsqrt(1.d0 + (ABSA/ABSB)**2)
*	    END IF
*      END IF
      PYTHAGOR = dsqrt((ABSA)**2 + (ABSB)**2)
      RETURN
      END
