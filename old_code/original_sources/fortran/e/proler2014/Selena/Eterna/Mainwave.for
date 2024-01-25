      SUBROUTINE MAINWAVE (NW,AMPLW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,
*     ===================  ------------------------------------->
     1          CUNIT,JGR,NAMEGR,AMPLFAC,FAZSHIFT,FREQGRP,
*                          ---------------------------------->
     2                     FREQSTA,FREQFIN,NSTA,NFIN,
*                          ------------------------>
     3                   DAM,FREQ,BOD,LINE,LP,mp, IOSS,kodsm,mgr)
*                          <----------- ------>
* 1.Search the MAIN WAVE in the given group and get its
*     amplitude DAM, frequency FREQ and amplitude factor BODYW.
* 2. Check of an OVERLAP amongst wave groups.
* 3. Output of table with parameters of MAIN WAVE in each group.

* FREQW - in Degrees/Hour
* FREQ  - in Cycles /Day

      Implicit none
      INTEGER*4    NW, JGR, mp,mgr, LP,  L74/74/, L78/78/
      INTEGER*2    NSTA, NFIN,  IW ,ioss
      REAL*8       AMPLFAC, FAZSHIFT, DAM,dam1, FREQ, BOD,fzz,azz,hsq
      REAL*8 AMPLW1(NW),AMPLW(NW),FREQW(NW), BODYW(NW), FREQSTA, FREQFIN
      LOGICAL*4    FREQGRP, TAKEN(NW)
      CHARACTER*1  RIGID
      CHARACTER*6  NAMEGR,woo
	character*70 linew
      CHARACTER*8  CUNIT
	character*12 foz,aoz 
      CHARACTER*24 EDITGRP/'.  Edit file .GRP please'/
      CHARACTER*64 LINE    ! Work string
	character*2  ocnout
      integer*1    kodsm

**	condef=42.1408348
**	open(77777, file='p.txt')
**	do iw=nsta, nfin
**	write(77777, *) namegr,'  ',amplw1(iw),' ',amplw(iw),' ',hsq
**      enddo
	if (kodsm==2 .or. kodsm==3 .or. kodsm==4) cunit='mm'
	if (kodsm==5 .or. kodsm==6) cunit='nrad'
	IF (kodsm==7 .or. kodsm==8 .or. kodsm==9) cunit='nstr'
      IF (NFIN.LT.NSTA.OR.NFIN.GT.NW) THEN
        WRITE (LP,"(' Group',I5,'. Wave numbers:',I5,' -',I4)")
     1         JGR,NSTA,NFIN
        LINE = 'Invalid Wave Number(s) In Group '//NAMEGR//EDITGRP
**        CALL STOP666 (L74,LINE,LP)
*            -------
      END IF
***	open (77777, file='a.txt')
      DAM   = -1.d20
      DAM1   = -1.d20
      DO  IW=NSTA,NFIN
*              write (LP,"(3i6,2f15.6)") iw,nsta,nfin,amplw(iw),bodyw(iw)
* Check of overlap:
        IF (.NOT.TAKEN(IW)) THEN
          TAKEN(IW) = .TRUE.
        ELSE
          WRITE (LINE,"('Wave',I5,
     1                 ' listed TWICE (and others may be)')")  IW
**          CALL STOP666 (L78,LINE,LP)
*              -------
        END IF
* Search of maximum AMPLW
*       BODYW(IW) = AMPLFAC
***      write (77777, *) nsta,' ',nfin,' ',amplw1(iw),' ',namegr
        IF (RIGID.EQ.'R')  BODYW(IW) = 1.d0
        IF (AMPLW1(IW).GT.DAM) THEN
          DAM  = AMPLW1(IW)
	    FREQ = FREQW(IW)
          BOD  = BODYW(IW)
        END IF
      END DO
	  dam1=dam
      if (kodsm==2 .or. kodsm==3 .or. kodsm==4 .or.kodsm==5 .or.
     1	 kodsm==6)  then
        IF (JGR.EQ.1) THEN
	     write (lp,'(" ")')
           WRITE (LP,"(23X,'MAIN WAVE theoretic parameters '/
     1    9X,'Delta-factors and phase lags for the Earth with ocean'/)")
           IF (FREQGRP) THEN

          WRITE (LP,113)  CUNIT
*| N Wave   <------- From...To ------->     AMPL.    FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
*| N Wave       From-To       From-To       AMPL     FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
  113     FORMAT ('   N Wave   <------- From...To ------->       AMPL.',
     1  '          FREQUENCY        '/
     2            '     Group     Cycle/Day        Numbers   ',A12,
     3  '       Cycle/Day         '  )
        ELSE
          WRITE (LP,114)  CUNIT
  114     FORMAT (69X,'Wahr-Dehant'/
     1            '   N Wave   From - To        ',
     1            'Amplitude  Fase Del.    DELTA'/
     2            6X,'Group',A23,'  Cycle/Day    ')
            END IF
          END IF
*|   N Wave              From-To             AMPL.    FREQUENCY  Freq_Transf_Function
*|     Group       Cycle/Day       Numbers  nm/s**2    Cycle/Day     Delta     Deg.
*|   1. Q1     0.501370 0.911390 282- 424   56.009266   0.893244   1.000000   0.000000   1.152572

      WRITE (LINE,"(I4)") NFIN
      LINE = adjustl(LINE)
*	WRITE(*,*) OCNOUT
*	PAUSE' '

	 else
        IF (JGR.EQ.1) THEN
	  write (lp,'(" ")')
        WRITE (LP,"(23X,'MAIN WAVE theoretic parameters '/
     1 9X,'Delta-factors and phase lags for the Earth with ocean'/)")
           IF (FREQGRP) THEN

          WRITE (LP,115)  CUNIT
*| N Wave   <------- From...To ------->     AMPL.    FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
*| N Wave       From-To       From-To       AMPL     FREQUENCY   Amplitude  Fase Del. Wahr-Dehant
  115     FORMAT ('   N Wave   <------- From...To ------->       AMPL.',
     1  '          FREQUENCY        Amplitude        Phase Lag.'/
     2            '     Group     Cycle/Day        Numbers   ',A12,
     3  '       Cycle/Day         Factor          Deg.'  )
        ELSE
          WRITE (LP,116)  CUNIT
  116     FORMAT (69X,'Wahr-Dehant'/
     1            '   N Wave   From - To       AMPL.    FREQUENCY  ',
     1            'Amplitude  Fase Del.    DELTA'/
     2            6X,'Group',A23,'  Cycle/Day    Factor     Deg.')
            END IF
          END IF
*|   N Wave              From-To             AMPL.    FREQUENCY  Freq_Transf_Function
*|     Group       Cycle/Day       Numbers  nm/s**2    Cycle/Day     Delta     Deg.
*|   1. Q1     0.501370 0.911390 282- 424   56.009266   0.893244   1.000000   0.000000   1.152572

      WRITE (LINE,"(I4)") NFIN
      LINE = adjustl(LINE)
*	WRITE(*,*) OCNOUT
*	PAUSE' '
	endif
	rewind mp
	do while(.not.eof(mp))
	 read(mp, '(a70)') linew
	 woo=adjustl(linew(2:6))
	 aoz=adjustl(linew(11:21))
	 foz=adjustl(linew(25:37))
	 read(aoz,'(f10.5)') azz					   
	 read(foz,'(f10.5)') fzz
	 if (woo.eq.namegr) then
	 amplfac=azz
	 fazshift=fzz
	 endif
	enddo
	if (kodsm==7 .or. kodsm==8 .or. kodsm==9 ) then
      rewind mgr
      do while(.not.eof(mgr))
	 read(mgr, '(a70)') linew
	 woo=adjustl(linew(2:6))
	 aoz=adjustl(linew(11:21))
	 read(aoz,'(f10.5)') azz					   
	 if (woo.eq.namegr) then
	 amplfac=azz
	 endif
	enddo
      endif
	if (kodsm==2 .or. kodsm==3 .or. kodsm==4 .or.kodsm==5 .or.
     1	 kodsm==6 .or. kodsm==7 .or. kodsm==8 .or. kodsm==9 ) then
	     IF (KODSM==7 .or. kodsm==8 .or. kodsm==9) THEN
	       dam= dam1*amplfac
	       fazshift=0.d0
	       freq=0.d0
	     endif
      IF (FREQGRP) THEN
        WRITE (LP,"(I4,A7,2(F9.6),I5,'-',A4,1X,4(1X,F15.10))")  JGR,
     1   NAMEGR,FREQSTA,FREQFIN,NSTA,LINE,DAM,FREQ
	
      ELSE
        WRITE (LP,"(I4,A7,1X,I4,'-',A4,1X,4(1X,F15.10))")
     1              JGR,NAMEGR,NSTA,LINE,DAM,FREQ
	 
      END IF
	else
        IF (FREQGRP) THEN
        WRITE (LP,"(I4,A7,2(F9.6),I5,'-',A4,1X,4(1X,F15.10))")  JGR,
     1   NAMEGR,FREQSTA,FREQFIN,NSTA,LINE,DAM,FREQ,AMPLFAC,FAZSHIFT
	
      ELSE
        WRITE (LP,"(I4,A7,1X,I4,'-',A4,1X,4(1X,F15.10))")
     1              JGR,NAMEGR,NSTA,LINE,DAM,FREQ,AMPLFAC,FAZSHIFT
	  endif
	endif
	
	
	
      RETURN
      END
