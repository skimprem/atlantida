
*            P R O L E T
* 2 - ¬≈–“» ¿À‹Õ€≈ —Ã≈Ÿ≈Õ»ﬂ
* 3 - —Ã≈Ÿ≈Õ»ﬂ SN
* 4 - —Ã≈Ÿ≈Õ»ﬂ WE
* COMPUTATION OF TIDAL EFFECT
* PR -iliv
* O  -cean
* L  -oad 
* ET -erna

* Parameters and functions removed at PRILET ---> PROLET:
* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
* COMP='Z', TIP='C', ETERGRP='GRP', MODE='R' RIGID='R', UNITS='uGal' only.
* RIGID, AZIM, ORIG - No need.
* WHATTODO was replaced with OK
* Removed output of file .GRF.
* Removed CTED development.

* INITIAL EPOCH = START MOMENT for computation (CMOMINIT)

* Wenzel's format "6" ("precise")   (i4,2i2,1x,3i2,6f10.3)
*|                  nm/s/s
*|C**************************************************************
*|77777777            0.000     0.000     0.000     0.000
*|19921125 140800  1226.128     6.870   803.679   467.678
*|19921125 140900  1227.583     6.903   805.466   467.568
*|19921125 141000  1228.986     6.941   807.252   467.432
*|...
*|99999999
*|88888888
*|123456789 123456789 123456789 123456789 123456789 123456789

      USE MSFLIB
      Implicit none
      INTEGER*4     MAXW,      MAXGR,     MAXOCN
      PARAMETER    (MAXW=1200, MAXGR=512, MAXOCN=15)

      TYPE (rccoord) CURPOS
      REAL*8 AMPLW1(MAXW),AMPLW(MAXW),FAZEW(MAXW),FREQW(MAXW),
     1    BODYW(MAXW),AZIM/0.d0/, GRAV, DC, SIROTA, DOLGOT,FAZSM(MAXW),
     2   TIDEGR, TIDE, TIDEBODY, TIDEOCN,TIDEGRS,HSM(MAXW),HS(MAXW),hsq,
     3            TM, JDINIT, JD, D1,GE,FAZS,SPI,PTN,TIDE1,FAZSMM(MAXW), 
     4              TIM0, GETTIM0, DLIT, STEP, TIM, TIMSTA, TOUT,
     5              DVAPI/6.283185307179586476925d0/
      REAL*8        AMPFACTOR[Allocatable](:),                        ! Maxgr
     1           FAZSHIFT [Allocatable](:),FAZSHIFT1 [Allocatable](:),! Maxgr
     2              AMPOCN[Allocatable](:),                           ! Nwocean
     3              FAZOCN[Allocatable](:),                            ! Nwocn
	4              AMPFACTOROC[Allocatable](:),
	5              FAZSHIFTOC [Allocatable](:)
      REAL*4        HEIGHT,  YPERONEI, XPERONEJ, R1/1.0/
	REAL*8        DTA0,DTA, l_str, hh
**      CHARACTER*48  SARDTEXT
      INTEGER*2     N1[Allocatable](:),   N2[Allocatable](:),         ! Maxgr
     1              NUMROCN[Allocatable](:),                          ! Nwocn
     2              NSTA, NFIN, JG, IW, IYC/0/, IFH/18/,
     3              IXS1/20/, IYS1/20/, IXSIZE/680/, IYSIZE/16/,				
     4              IXTEXT/560/, IYTIM
      INTEGER*4     NGR/1/, IC/0/, NRES, NW, NWOCN, JD45, JJ,  !NSUT,
     1              LENPATH/0/, KOLOR, IDUMMY4, IERR, L0/0/, L10/10/,
* Files:
     A  MGRW/1/, MOUT/3/, LP/6/, IUN4/4/, IUN14/14/, MUTC/8/, LMIN1/-1/
				  
     	INTEGER*4     RESUL, AW/7/, AWS/9/, MPPR/13/, MP/11/,MGR/12/, 
     1              MG/14/, MGRWW/10/
	CHARACTER*4   WOO, WOO1,woo2
	CHARACTER*5   CHEOF/'-EOF-'/
	INTEGER*4     KOLST, numb
	INTEGER       IR
	INTEGER*1     KODSM, DEGREE(MAXW) 
	INTEGER*2     W,L,i,j,IOSS,ii
	CHARACTER*70  LINEW,LINEA,lin,line/' '/
	CHARACTER*7   factas,fazas
	CHARACTER*8   zn1,zn2
	REAL*8        AMPL,SAMPL,FOZ,AOZ,pi, rspi,gspi
	real*8        condef 
	real*4        cs,ss,facta,aza,faza,ampli,delta
	CHARACTER*12  KA,aoo,foo,tp,oo,F1,F2
	CHARACTER*5   KW,KL 
      CHARACTER*1   OCNOUT, CHARN/'N'/, CHART/'T'/
      CHARACTER*2   COMP/'Z'/
      CHARACTER*4   MODEL/'TAMU'/, BLANK4/' '/
      CHARACTER*6   NAMEGR[Allocatable](:),                           ! Ngr
     1              NAMEWAV[Allocatable](:)                           ! Nwocn
      CHARACTER*8   DENMES, CUNIT/'nm/s**2'/
      CHARACTER*9   YYYYMMDD
      CHARACTER*24  PRGNAM/'Prolet'/
      CHARACTER*12  PUNKT
      CHARACTER*48  FILNAM(4), FILINI/'PROLET.INI'/
*                   1) INPUT Wave groups       3) OUTPUT for SEAMER
*                   2) The same for OcLoadCor  4) OUTPUT Messages
      CHARACTER*260 FULLPATH/' '/
      CHARACTER*21  CMOMINIT, CMOM
      CHARACTER*30  SAPKA/'Body+Ocean     BODY      Ocean'/
      LOGICAL*4     OUTALL/.TRUE./, ERROR
* By default:
      DATA  FILNAM/'Ledovo.grw',  ' ',
     1             'RESULTS.dat', 'PROTOCOL.prn'/,
     2      PUNKT/'Protvino'/, SIROTA/54.86667/, DOLGOT/37.2166/,
     3      OCNOUT/'N'/, HEIGHT/120./,
     4      CMOMINIT/'2008 0601 0000'/, DLIT/31.d0/, STEP/60.d0/

**     CALL OPWINDOW (PRGNAM)
	type(qwinfo)::qw
	qw.type=qwin$max
	resul=setwsizeqq(qwin$framewindow,qw)
	call opwindow(prgnam)
	D1=2.63358352855
	GE=9.79828685
      condef=42.140835
*          --------
      CALL BEGIN (PRGNAM,FILNAM,FILINI,
*          -----
     1            PUNKT,SIROTA,DOLGOT,HEIGHT,OCNOUT,
     2            CMOMINIT,DLIT,STEP,NRES,
     3            MAXGR,NGR,MAXOCN,NWOCN,
     5            IFH,IYC,FULLPATH,LENPATH,MGRW,MOUT,LP,KODSM)
	 SPI=(SIROTA*DVAPI)/360.d0
	rspi=6371000.d0*(1.d0+0.00335282*(0.333333333-sin(spi)*sin(spi)))
	gspi=9.79828685*(1.d0+0.0053024*sin(spi)*sin(spi))

      ALLOCATE (AMPFACTOR(NGR),FAZSHIFT(NGR),N1(NGR),N2(NGR),
     1	FAZSHIFT1(NGR),
*     """"""""
     2AMPFACTOROC(NGR),FAZSHIFTOC(NGR),NAMEGR(NGR), STAT=IERR)
      IF (IERR.NE.0)  CALL STOPMEMO ()
*                          --------
      IF (OCNOUT.EQ.'Y') THEN
        ALLOCATE (AMPOCN(NWOCN), FAZOCN(NWOCN), NUMROCN(NWOCN),
*       """"""""
     1            NAMEWAV(NWOCN), STAT=IERR)
        IF (IERR.NE.0)  CALL STOPMEMO ()
*                            --------
      END IF
*                        write (*,*) 'cmominit=',cmominit
      CALL CHTIM (CMOMINIT,CHARN,ERROR,JD45,IDUMMY4,TIMSTA)
*          -----
      TIM0 = GETTIM0 (CHART,TIMSTA,L0,BLANK4)  ! TIM0 at New Year moment
*            -------
      CALL UTC2TDT (CMOMINIT(1:9),DTA0,YYYYMMDD,MUTC,LP)
*          ------   ------------> <------------ ------>
*                              write (lp,*) 'cmominit=',cmominit
*                              write (lp,*) 'UTC2YDY: dta0',dta0
* JDINIT - Julian date for initial epoch
      CALL CMOMJDAY (CMOMINIT,JDINIT,LP)
*          --------  -------> <----- ->
* Tidal force development from tidal potential development
      CALL ETPOTA (MODEL,SIROTA,DOLGOT,HEIGHT,GRAV,AZIM,
*          ------
     1             IC,CMOMINIT,JDINIT,DTA0,
     2             MAXW,NW,AMPLW,FREQW,FAZEW,BODYW,CHARN,CUNIT,
     3             OUTALL,IUN4,IUN14,LP,AW,KODSM,DEGREE,rspi,gspi)
*                         write (lp,"(a13,a5,4f15.6)") 'From ETPOTA:',
*     1             					            'M2',amplw(900),fazew(900)*57.29578,
*     2                          freqw(900)
*       pause
      if (kodsm==2 .or. kodsm==3 .or. kodsm==4 .or.
     1 kodsm==5 .or. kodsm==6) then
     	WRITE (MOUT,"(/' '/)")
     
      else 
      WRITE (MOUT,"(/' Constant term (Mo+So) =',F9.3/)")
     1                 AMPLW(1) + AMPLW(2)
	endif
	 REWIND MGRW
	
	
	DO  WHILE (LINE(1:4).NE.'C***'.AND.LINE(1:4).NE.'—***')   ! lat/rus
          READ (MGRW,"(A4)",IOSTAT=IERR)  LINE
	
          IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM(1),LMIN1)
*                               --------
        END DO
        
**      OPEN (aws,file='\ATLANTIDA31\WORK\ssampl.txt')
**	open(mppr,file='\ATLANTIDA31\WORK\pr.txt')
	OPEN (aws,file='ssampl.txt')
	open(mppr,file='pr.txt')
	rewind aw
	woo=' '
	woo1=' '

	ampl=0.00						
	sampl=0.00
	foz=0.00
	aoz=0.00
	kolst=0
	linew=' '
	ka=' '
	do while(woo.ne.'***')
	 read(aw,'(a70)') linew
	 woo=adjustl(linew(2:5))
	 if(woo.ne.' ') then
	  ka=adjustl(linew(9:22))
	  read(ka,'(f12.8)') ampl
	  write(aws,'(a5,4x,f12.8)') woo,ampl
	  kolst=kolst+1
	 endif
	 ampl=0.00
	enddo

**		OPEN (4,FILE='\ATLANTIDA31\WORK\EX.TXT')
	OPEN (4,FILE='EX.TXT')
	rewind mgrw
	KW=' '
	LINEW=' '
	woo=' '
	aoo=' '
	foo=' '
	W=0
	L=0
	i=1
	ii=0
	do while(.not.eof(mgrw))
	 READ(mgrw,'(A70)') LINEW
	 IF (LINEW(1:11).EQ.'C**********') THEN
**      IF (LINEW(1:11).EQ.'C***') THEN
	  ii=4 
	  LINEW=' '
	  
	  READ(mgrw,'(A70)') LINEW
	  KW=LINEW(2:7)
	  READ(KW,'(I6)') W
**	open(963, file='d.txt')
**	write(963, *) w
	  linew=' '
	   do while(i<=w)
	    read(mgrw,'(a70)') linew
	    write(4,*) linew
	
	    i=i+1
	   enddo
	
 
*	    rewind 4
*	    allocate(ao(w),stat=ir)
*	    if(ir.ne.0) then
*	     stop
*	    endif
*	    ir=0
*	    allocate(fo(w), stat=ir)
*	    if(ir.ne. 0) then
*	     stop
*	    endif
*	    allocate(wo(w), stat=ir)
*	    if(ir.ne.0) then
*	     stop
*	    endif
*	    i=1
	   
*	     do while(.not.eof(4))
*	      LINEW=' '
*	      read(4,'(A70)') LINEW
*	      woo=LINEW(3:6)
*	      wo(i)=woo
**	write(*,*) woo
**	pause' '
*	      aoo=linew(15:22)
*	      read(aoo,'(f12.8)') ao(i)
*	      foo=linew(25:32)
*	      read(foo,'(f12.8)') fo(i)
*		  i=i+1
*	     enddo
	 endif
	enddo
	rewind mgrw
**	open(mp,file='\ATLANTIDA31\WORK\waf.txt')
      open(mp,file='waf.txt')
*	if(ii==4) then
	 rewind 4
	 rewind mgrw
	 rewind aws
	 LINEW=' '
	 kl=' '
	 woo=' '
	 woo1=' '
	 woo2=' '
	 foo=' '
	 linea=' '
	 cs=0.00
	 ss=0.00
	 delta=0.00
	 pi=3.14159265
	 ampli=0.00
	JG=1
**	open (mgr, file='\ATLANTIDA31\WORK\deltaf.txt')
**	open (mg, file='\ATLANTIDA31\WORK\amp.txt')
	open (mgr, file='deltaf.txt')
	open (mg, file='amp.txt')
	 do while(.not.eof(mgrw))
	  read(mgrw,'(a70)') linew
	  if(linew(1:4).eq.'C***') then
**      IF (LINEW(1:11).EQ.'C**********') THEN
	   linew=' '
	   read(mgrw,'(a70)') linew
	   kl=linew(2:7)
	   read(kl,'(i5)') l
**	 open(88888, file='c.txt')
**	 write(88888,*)l,kl  
	   do while(l/=0)
	   	linew=' '
		read(mgrw,'(a70)') linew
	    woo=adjustl(linew(53:56))
		foo=adjustl(linew(35:42))
	    F1=ADJUSTL(LINEW(14:22))
          F2=ADJUSTL(LINEW(24:32))
	    READ(F1,'(F12.8)') FAZSM(JG)
	    READ(F2,'(F12.8)') FAZSMM(JG)
*		write(*,*) woo  
*	pause' '
          read(foo,'(f12.8)') delta
	    
		write(mgr,'(a5,4x,f12.8,1X,F12.8)') woo,delta
	    l=l-1
	JG=JG+1
	   enddo
	  endif
	 enddo
	    rewind mgr
	    j=1
	rewind 4
	linea=' '
	linew=' '
	foo=' '
	delta=0.00
	woo=' '
	foz=0.00
	aoz=0.00
	tp=' '
	oo=' '
*	write(*,*) w
*	pause' '
	    do while(w>0)
	read(4,'(a70)') linea
	woo2=adjustl(linea(2:6))
**      woo2=adjustl(linea(54:55))

	tp=adjustl(linea(15:22))
	foo=adjustl(linea(24:32))
	read (tp,'(f12.8)') aoz     
	read(foo,'(f12.8)') foz
	     
*	write(*,*) woo2
*	pause' '
           rewind mgr
           do while(.not.eof(mgr))
	     read(mgr,'(a70)') linew
	     woo=adjustl(linew(2:6))
	     foo=adjustl(linew(11:24))
	     read(foo,'(f12.8)') delta
	     if (woo2.eq.woo) then
*	      write(*,*) woo2
*	pause' '
            write(mg,'(a5,3(4x,f12.8))') woo2, delta,foz,aoz
	       
            endif
	     enddo
	     w=w-1
	    enddo
	rewind aws
	rewind mg
	linew=' '
	linea=' '
	woo2=' '
	foo=' '
	tp=' '
	oo=' '
	      do while(kolst>0)
	       read(aws,'(a70)')linea
		   woo1=adjustl(linea(2:5)) 
	       aoo=adjustl(linea(10:21))
	       read(aoo,'(f12.8)') ampli
	       rewind mg
	     do while(.not.eof(mg))
	      read(mg,'(a70)') linew
	      woo2=adjustl(linew(2:6))
	      tp=adjustl(linew(11:20))
		  foo=adjustl(linew(25:36))
		  oo=adjustl(linew(41:52))
		  read(tp,'(f12.8)') delta
		  read(foo,'(f12.8)') foz
		  read(oo,'(f12.8)') aoz 
	       if(woo1.eq.woo2) then
*	write(*,*) woo1
*	pause' '
           
	        IF(OCNOUT.EQ.'Y') THEN
	        cs=ampli*delta+aoz*cos(foz*pi/180.00)
	        ss=aoz*sin(foz*pi/180.00)
	        ELSE
	        CS=AMPLI
	        SS=0
	        ENDIF
            
	        aza=sqrt(cs*cs+ss*ss)
	        faza=atan(ss/cs)*(180.00/pi)
	        facta=aza/ampli
	        write(mp,'(a5,4x,f12.8,4x,f12.8)') woo1, facta, faza
	        write(mppr,'(a5,3(4x,f12.8))') woo1, cs,ss, aza
	       end if 
	      enddo
           kolst=kolst-1
	
	    end do
	 	      
	REWIND MP  
*	end if		         

*	
	REWIND (MGR)
*       ------
      LINEW=' '
	JG=1
	FOO=' '
**	open (7777, file='a1.txt')     
	     do while(.not.eof(mgr))
	     read(mgr,'(a70)') linew
	     foo=adjustl(linew(11:24))
	     read(foo,'(f12.8)') HS(JG)
**	write (7777, *) jg,'  ',hs(jg),'  ',linew(2:6)       
	     JG=JG+1
	     enddo
        
	REWIND MGRW
	rewind mgr

	
      if (kodsm==0) then
	DO  JG=1,NGR
*                  
          NSTA   = N1(JG)
          NFIN   = N2(JG)
	   
          DO  IW=1,MAXW
                     
**	      AMPLW1(IW)=AMPLW(IW)*BODYW(IW)
       AMPLW1(IW)=AMPLW(IW)
	    END DO
      
	 END DO
           
	else
	
**      SPI=(SIROTA*DVAPI)/360.d0
**	rspi=6371000.d0*(1.d0+0.00335282*(0.333333333-sin(spi)*sin(spi)))
**	gspi=9.79828685*(1.d0+0.0053024*sin(spi)*sin(spi))
        
        DO  JG=1,NGR
*      
        
          NSTA   = FAZSM(JG)
		NFIN   = FAZSMM(JG)
	  FAZS=FAZSM(JG) 
**      hsq=hs(jg)
	DO  IW=1,MAXW
      	        
      IF (KODSM < 2) THEN
	AMPLW1(IW)=AMPLW(IW)*BODYW(IW)
	endif
	IF (KODSM==7 .or. kodsm==8 .or. kodsm==9) THEN
	  
**         AMPLW1(iw)=condef*AMPLW(iw)*hsq
	   amplw1(iw)= condef*amplw(iw)   
      endif
	
      IF (DEGREE(IW)==2) THEN
	  IF (KODSM==2) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN   ! œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0 
		hh=0.00016
		pi=dvapi/2                                       ! 
	    PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                 !   
	    IF (PTN>=0.d0) THEN                             !
	     AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*       !
     1 (1.5*dsin(SPI)*dsin(SPI)-0.5+((4*pi/5)**(1.0/2.0)*hh))*1000.d0  
     	    ENDIF                                           !
          IF (PTN<0.d0) THEN                              !
	     AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*       !
     1 (1.5*dsin(SPI)*dsin(SPI)-0.5+((4*pi/5)**(1.0/2.0)*hh))*1000.d0         
	    ENDIF                                           !
	    ENDIF
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN      !  œ–Œ¬≈–≈ÕŒ
	    AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*dcos(SPI)* !
	1    dcos(SPI)*1000.d0                                 !
	    ENDIF                                              !
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN           !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                    !
		PTN=dsin(SPI)*dcos(SPI)                                     !
		IF (PTN>0.d0) THEN                                          !
	   AMPLW1(IW)=2*D1/GE*AMPLW(IW)*HS(JG)*dsin(SPI)*dcos(SPI)*1000.d0                                                     !
	    ENDIF                                                        !    
          IF (PTN<0.d0) THEN                                           ! 
	   AMPLW1(IW)=2*D1/GE*AMPLW(IW)*HS(JG)*dsin(SPI)*dcos(SPI)*1000.d0                                                     !
	    ENDIF                                                        !
	    ENDIF                                                        !
	  ENDIF 
        IF (KODSM==3) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                   ! 
	    PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                            !
	    IF (PTN>0.d0) THEN                                         !
	    AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*3.d0*dsin(SPI)*    !
     1	dcos(SPI)*1000.d0                                         ! 
	    ENDIF                                                      !
          IF (PTN<0.d0) THEN                                         !
	    AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*3.d0*dsin(SPI)*    !
     1	dcos(SPI)*1000.d0                                         !
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !œ–Œ¬≈–≈ÕŒ    
	    AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*dsin(2.d0*SPI)*1000.d0     !
	    ENDIF                                                      !
          IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                !
		PTN=dsin(SPI)*dcos(SPI)
		l_str=0.00064                                 !
	    IF (PTN>0.d0) THEN                                      !
	  AMPLW1(IW)=2*D1/GE*AMPLW(IW)*(HS(JG)*dcos(2*SPI)-l_str)*1000.d0
	    ENDIF                                                   !
          IF (PTN<0.d0) THEN                                      !
	   AMPLW1(IW)=2*D1/GE*AMPLW(IW)*(HS(JG)*dcos(2*SPI)-l_str)*1000.d0
	    ENDIF                                                   !
	    ENDIF                                                   !  
	  ENDIF 
        IF (KODSM==4) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	    AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000.d0
	    ENDIF
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !œ–Œ¬≈–≈ÕŒ
	    AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*2*dcos(SPI)*1000.d0 !
	    ENDIF                                                   !
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                !
		PTN=dsin(SPI)*dcos(SPI)                                 !
		IF (PTN>0.d0) THEN                                      ! 
	    AMPLW1(IW)=2*D1/GE*AMPLW(IW)*HS(JG)*dsin(SPI)*1000.d0
	    ENDIF                                                   !
          IF (PTN<0.d0) THEN                                      !
	    AMPLW1(IW)=2*D1/GE*AMPLW(IW)*HS(JG)*dsin(SPI)*1000.d0
	    ENDIF                                                   !
	    ENDIF                                                   !
	  ENDIF 
	ENDIF
	IF (DEGREE(IW)==3) THEN
        IF (KODSM==2) THEN
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN     !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                  !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)                   !
	    IF (PTN>0.d0) THEN                                        ! 
	    AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)* ! 
     1	HS(JG)*dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)*1000.d0      !
	    ENDIF                                                     !
          IF (PTN<0.d0) THEN                                        !
	    AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)* ! 
     1	HS(JG)*dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)*1000.d0     !
	    ENDIF                                                     !
	    ENDIF                                                     !
          IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     ! 
	    IF (PTN>0.d0) THEN                                    !
	    AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*  !
	1    dcos(SPI)*dcos(SPI)*dsin(SPI)*1000.d0               !
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !
	    AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)* !
	1    dcos(SPI)*dcos(SPI)*dsin(SPI)*1000.d0                !
	    ENDIF                                                 !
	    ENDIF                                                 !
          IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   !
          IF (PTN>0) THEN                                       !
	    AMPLW1(IW)=(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)* !
*     1 (2.5*(dsin(SPI)**3)-1.5*dsin(SPI))*dcos(DC)
     1    (2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI))*1000.d0 !
	    ENDIF                                                 !
          IF (PTN<0) THEN                                       !
	    AMPLW1(IW)=(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)* !
*     1 (2.5*(dsin(SPI)**3)-1.5*dsin(SPI))*dcos(DC)
     1    (2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI))*1000.d0 !
	    ENDIF                                                 !
	    ENDIF
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*(dcos(SPI)**3)*1000.d0
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          AMPLW1(IW)=D1/GE*AMPLW(IW)*HS(JG)*(dcos(SPI)**3)*1000.d0
		ENDIF		                                          ! 
	    ENDIF	                                              ! 	                                               
	  ENDIF
        IF (KODSM==3) THEN
          IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
          IF (PTN>0.d0) THEN                                    !
	    AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*  !
     1  dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*1000.d0
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !
	    AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*   !
     1    dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*1000.d0
	    ENDIF                                                         !
	    ENDIF                                                         !
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
	    IF (PTN>0.d0) THEN		                              ! 
	    AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*  !
     1	HS(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*  !
     2    dcos(SPI)+1)*1000.d0                                ! 
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN		                              !
	    AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*  !
     1	HS(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*  !
     2    dcos(SPI)+1)*1000.d0                                      ! 
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   ! 
          IF (PTN>0.d0) THEN                                    !
	    AMPLW1(IW)=(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*    !
     1    (7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*1000.d0 !
	    ENDIF                                                      !
          IF (PTN<0.d0) THEN                                         !
	    AMPLW1(IW)=(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*    !
     1    (7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*1000.d0 ! 
	    ENDIF                                                      !
          ENDIF
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          AMPLW1(IW)=3*D1/GE*AMPLW(IW)*HS(JG)*            !
     1	(dcos(SPI)**2)*dsin(SPI)*1000.d0                    !                         
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          AMPLW1(IW)=3*D1/GE*AMPLW(IW)*HS(JG)*            !
     1	(dcos(SPI)**2)*dsin(SPI)*1000.d0                   !                                           
		ENDIF		                                          ! 
	    ENDIF	          	                                  !                    
	  ENDIF
	  IF (KODSM==4) THEN
          IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
          IF (PTN>0.d0) THEN                                    ! 
	    AMPLW1(IW)=3*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*  !
     1    dcos(SPI)*dsin(SPI)*1000.d0                         !
          ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !      
	    AMPLW1(IW)=3*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HS(JG)*  ! 
     1    dcos(SPI)*dsin(SPI)*1000.d0                         !
          ENDIF                                                 !
	    ENDIF                                                 !
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
	    IF (PTN>0) THEN	  	                                  !
	    AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*  !
     1	HS(JG)*(5*dsin(SPI)*dsin(SPI)-1)*1000.d0                !
	    ENDIF                                                      ! 
          IF (PTN<0) THEN	  	                                       !
	    AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*  !
     1	HS(JG)*(5*dsin(SPI)*dsin(SPI)-1)*1000.d0                 !
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	    AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000.d0
	    ENDIF 
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          AMPLW1(IW)=3*D1/GE*AMPLW(IW)*HS(JG)*            !
     1	(dcos(SPI)**2)*1000.d0                               !                         
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          AMPLW1(IW)=3*D1/GE*AMPLW(IW)*HS(JG)*            !
     1	(dcos(SPI)**2)*1000.d0                              !                                           
		ENDIF		                                          ! 
	    ENDIF	   	 
	  ENDIF
	ENDIF
	IF (DEGREE(IW)<2 .or. DEGREE(IW)>3) THEN
      AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000.d0
	endif
*                if (mod(jj,10).eq.1.and.iw.eq.900)
*                if (mod(jj,10).eq.1.and.jg.eq.9)
*    1               write (lp,"(i4,6f10.4)")
*    2                iw,tm/dvapi*24.d0,amplw(iw),bodyw(iw),
*    3                fazshift(jg)*57.29578,dc*57.29578
*    3                fazew(iw),freqw(iw),dc*57.29578
      
      IF (KODSM==5) THEN
	   IF (DEGREE(IW)==2) THEN
	     IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                   ! 
	    PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                            !
	    IF (PTN>0.d0) THEN                                         !
	  AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*3.d0*dsin(SPI)*    !
     1	dcos(SPI)*1000000000.d0                                        ! 
	    ENDIF                                                      !
          IF (PTN<0.d0) THEN                                         !
	  AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*3.d0*dsin(SPI)*    !
     1	dcos(SPI)*1000000000.d0                                         !
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !œ–Œ¬≈–≈ÕŒ    
	  AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*dsin(2.d0*SPI)*
     1	  1000000000.d0
	    ENDIF                                                      !
          IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                !
		PTN=dsin(SPI)*dcos(SPI)
		l_str=0.d0                                 !
	    IF (PTN>0.d0) THEN                                      !
	    AMPLW1(IW)=2*D1/(rspi*gspi)*AMPLW(IW)*(HS(JG)*  
     1	dcos(2*SPI)-l_str)*1000000000.d0                                     !
	    ENDIF                                                   !
          IF (PTN<0.d0) THEN                                      !
	    AMPLW1(IW)=2*D1/(rspi*gspi)*AMPLW(IW)*(HS(JG)*  
     1	dcos(2*SPI)-l_str)*1000000000.d0                                              
	    ENDIF                                                   !
	    ENDIF                       
	       
	
	   endif
         IF (DEGREE(IW)==3) THEN
	    IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
          IF (PTN>0.d0) THEN                                    !
	 AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1  HS(JG)*dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*
	2 1000000000.d0
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !
	    AMPLW1(IW)=1.5*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*   !
     1 HS(JG)*dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*
	2 1000000000.d0
	    ENDIF                                                         !
	    ENDIF                                                         !
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
	    IF (PTN>0.d0) THEN		                              ! 
	AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1	HS(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*  !
     2    dcos(SPI)+1)*1000000000.d0                                 ! 
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN		                              !
	AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1	HS(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*  !
     2    dcos(SPI)+1)*1000000000.d0                                     ! 
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   ! 
          IF (PTN>0.d0) THEN                                    !
	    AMPLW1(IW)=(5**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*    !
     1    (7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*
     2    1000000000.d0 !
	    ENDIF                                                      !
          IF (PTN<0.d0) THEN                                         !
	    AMPLW1(IW)=(5**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*    !
     1    (7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*
     2     1000000000.d0 ! 
	    ENDIF                                                      !
          ENDIF
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          AMPLW1(IW)=3*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*            !
     1	(dcos(SPI)**2)*dsin(SPI)*1000000000.d0                    !                         
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          AMPLW1(IW)=3*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*            !
     1	(dcos(SPI)**2)*dsin(SPI)*1000000000.d0                     !                                           
		ENDIF		                                          ! 
	    ENDIF	          	    
	
	   endif
	endif
	
	IF (KODSM==6) THEN
	   IF (DEGREE(IW)==2) THEN
	     IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	    AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000000000.d0
	    ENDIF
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !œ–Œ¬≈–≈ÕŒ
	    AMPLW1(IW)=D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*2*dcos(SPI)*
     1    1000000000.d0
	    ENDIF                                                   !
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                !
		PTN=dsin(SPI)*dcos(SPI)                                 !
		IF (PTN>0.d0) THEN                                      ! 
	    AMPLW1(IW)=2*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(SPI)*
	1    1000000000.d0
	    ENDIF                                                   !
          IF (PTN<0.d0) THEN                                      !
	    AMPLW1(IW)=2*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(SPI)*
     1    1000000000.d0
	    ENDIF                                                   !
	    ENDIF              
	
	   endif
	   IF (DEGREE(IW)==3) THEN
	    IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
          IF (PTN>0.d0) THEN                                    ! 
	AMPLW1(IW)=3*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*  !
     1    dcos(SPI)*dsin(SPI)*1000000000.d0                         !
          ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !      
	AMPLW1(IW)=3*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*  ! 
     1    dcos(SPI)*dsin(SPI)*1000000000.d0                          !
          ENDIF                                                 !
	    ENDIF                                                 !
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
	    IF (PTN>0) THEN	  	                                  !
	AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1	HS(JG)*(5*dsin(SPI)*dsin(SPI)-1)*1000000000.d0                !
	    ENDIF                                                      ! 
          IF (PTN<0) THEN	  	                                       !
	AMPLW1(IW)=3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1	HS(JG)*(5*dsin(SPI)*dsin(SPI)-1)*1000000000.d0                 !
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	    AMPLW1(IW)=AMPLW(IW)*BODYW(IW)*1000000000.d0
	    ENDIF 
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          AMPLW1(IW)=3*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*            !
     1	(dcos(SPI)**2)*1000000000.d0                               !                         
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          AMPLW1(IW)=3*D1/(rspi*gspi)*AMPLW(IW)*HS(JG)*            !
     1	(dcos(SPI)**2)*1000000000.d0                               !                                           
		ENDIF		                                          ! 
	    ENDIF	   	 
	
	   endif
	endif
          
	
        END DO
	   
        END DO
	
      ENDIF

      
      CALL INLISP (FILNAM(1),IYC,NW,AMPLW,AMPLW1,FREQW,BODYW,FAZSM,
*          ------
     1             NGR,NAMEGR,AMPFACTOR,FAZSHIFT,N1,N2,fazshift1,
     2             NWOCN,NAMEWAV,AMPOCN,FAZOCN,NUMROCN,hsq,
     3  CUNIT,MGRW,MOUT,LP,HSM,mp,ioss,mgr,AMPFACTOROC,FAZSHIFTOC,kodsm)
**     3             CUNIT,MGRW,MOUT,LP,HSM) 
      IF (OCNOUT.EQ.'N')  WRITE (MOUT,"(/20X,'BODY')")
      IF (OCNOUT.EQ.'Y')  WRITE (MOUT,"(/A45)")  SAPKA
      WRITE (MOUT,"('C',44('*'))")
      WRITE (MOUT,"(A12,3X,3F10.3)")  PUNKT,R1
      WRITE (MOUT,"('77777777',12X,'0.000')")
      WRITE (LP,85)  CMOMINIT,JDINIT,DTA0
   85 FORMAT (/' START   ',A14/
     1         ' JULIAN DATE',F15.4,' Correction to UTC',F9.2,' s'/)
      IDUMMY4 = focusqq (0)
      IDUMMY4 = setactiveqq (0)
      call gettextposition (CURPOS)
      IYC   = 30
      IYTIM = IYC
**      SARDTEXT = 'Computing and Writing '//FILNAM(3)
**      CALL SARDINIT (IXS1,IYC,IYS1,IXSIZE,IYSIZE,L0,NRES,SARDTEXT,
*          --------
**     1               L10,KOLOR,YPERONEI,XPERONEJ)

      TIM = TIMSTA - STEP
      JJ  = 0
**    open(77777, file='a.txt')
	numb=0
      DO
        JJ = JJ + 1
        IF (JJ.GT.NRES)  EXIT
        TIM = TIM + STEP
        CALL TIMCH (TIM,CHARN,CMOM,DENMES)
*            -----
*                            write (*,*) '     cmom=',cmom
*                            pause ' '
*                            write (lp,*) 'yyyymmdd=',yyyymmdd
*                            write (lp,*) 'ETMUTC:  dta',dta
         IF (CMOM(1:9).GT.YYYYMMDD)
     1      CALL UTC2TDT (CMOM(1:9),DTA,YYYYMMDD,MUTC,LP)
*                -------
* ÒÚÓ„Ó ÔÓ ¬ÂÌˆÂÎ˛ (ÔÓÔ‡‚ÍÛ DTA ÒÏÓÚÂÚ¸ ÚÓÎ¸ÍÓ ‚ Ì‡˜‡ÎÂ ·ÎÓÍ‡) Ì‡‰Ó ·˚ÎÓ ·˚:
*       IF (jj.eq.1)  call etmutc (jd,dta,tjmutc,outall,lp)
* Ë ‚ ˝ÚÓÏ ÒÎÛ˜‡Â ‰Îˇ “ÛËÌ‡ Ò 1990 0101 Í ÍÓÌˆÛ Ú‡·ÎËˆ˚ ÔÓÔ‡‚ÓÍ (1999 0101),
* Ú.Â. Á‡ 9 ÎÂÚ, Ì‡·Â„‡ÂÚ ‡ÒıÓÊ‰ÂÌËÂ Ò PREDICT ‚ ÒËÎÂ ÚˇÊÂÒÚË
* ÔËÏÂÌÓ 0.05 ÏÍ√‡Î.

        CALL CMOMJDAY (CMOM,JD,LP)
*            --------
        TM = (JD - JDINIT + (DTA-DTA0)/86400.d0) *DVAPI
*                ÒÛÚ       ÒÂÍÛÌ‰˚ ---> ÒÛÚ
        TIDEBODY = 0.d0
        TIDEOCN  = 0.d0
	TIDE = 0.d0
*        if (jj.eq.1. and.ic.ne.9) write (lp,*)
*    1   'N        TM        A        B       Fazew     Freq   fase*rad'
      if (kodsm==0) then
	DO  JG=1,NGR
*                  if (jj.eq.1) write (lp,"(i5,f10.5)") jg,ampfactor(jg)
          TIDEGR = 0.d0
          NSTA   = N1(JG)
          NFIN   = N2(JG)
	   
          DO  IW=NSTA,NFIN
            DC     = FREQW(IW)*TM + FAZEW(IW) + FAZSHIFTOC(JG)   ! wave phase
          
	      TIDEGR = TIDEGR + AMPLW(IW)*BODYW(IW)*dcos(DC)
**       TIDEGR = TIDEGR + AMPLW(IW)*BODYW(IW)
	  END DO
**	numb=numb+1
**	 if (jj==2) write (77777, *) numb,TIDEGR
*                if (mod(jj,10).eq.1.and.iw.eq.900)
*                if (mod(jj,10).eq.1.and.jg.eq.9)
*    1               write (lp,"(i4,6f10.4)")
*    2                iw,tm/dvapi*24.d0,amplw(iw),bodyw(iw),
*    3                fazshift(jg)*57.29578,dc*57.29578
*    3                fazew(iw),freqw(iw),dc*57.29578
          
	
          TIDEBODY = TIDEBODY + TIDEGR*AMPFACTOROC(JG)
*                        write (lp,*) ' '
        
	 END DO
      
**	if (jj==2) write (77777, *) tidebody
        TIDE = TIDEBODY
        TIDE1=TIDEBODY
	
**       WRITE (77777,*)  TIDEBODY 
      
        IF (OCNOUT.EQ.'Y') THEN
          DO  JG=1,NWOCN
            IW = NUMROCN(JG)
            DC = FREQW(IW)*TM + FAZEW(IW) + FAZOCN(JG)   ! wave phase
            TIDEOCN = TIDEOCN + dcos(DC)*AMPOCN(JG)
*                if (mod(jj,10).eq.1.and.iw.eq.900) write
*    1               (lp,"(i4,6f10.4)") iw,tm/dvapi*24.d0,
*    2                dc*57.29578
          END DO
          TIDE = TIDE + TIDEOCN
        END IF
*        IF (COMP.EQ.'1')  TIDE = -TIDE
        TOUT = (TIM-TIM0) / 86400 000.d0
        CMOM = CMOM(1:4)//CMOM(6:14)//CMOM(16:17)
	
        IF (OCNOUT.EQ.'Y') THEN
*          WRITE (MOUT,"(A15,3(1X,F9.3))")  CMOM,TIDE,TIDEBODY,TIDEOCN
      WRITE (MOUT,"(A15,3(1X,F9.3))")  CMOM,TIDE,TIDE1,TIDEOCN
        ELSE
	    
          WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE
        END IF
	else
**      SPI=(SIROTA*DVAPI)/360.d0
**	rspi=6371000.d0*(1.d0+0.00335282*(1/3-sin(spi)*sin(spi)))
**	gspi=9.79828685*(1.d0+0.0053024*sin(spi)*sin(spi))
	   DO  JG=1,NGR
*                  if (jj.eq.1) write (lp,"(i5,f10.5)") jg,ampfactor(jg)
          TIDEGR = 0.d0
	TIDEGRS = 0.d0
          NSTA   = N1(JG)
          NFIN   = N2(JG)
	    FAZS=FAZSM(JG)
	
	DO  IW=NSTA,NFIN
	
       DC     = FREQW(IW)*TM + FAZEW(IW) + FAZSHIFT1(JG)   ! wave phase
	
            TIDEGR = TIDEGR + AMPLW(IW)*BODYW(IW)*dcos(DC)
      IF (KODSM < 2) THEN
	TIDEGRS=0.d0
	endif
      IF (DEGREE(IW)==2) THEN
	  IF (KODSM==2) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN   ! œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0 
		hh=0.00016
		pi=dvapi/2                                       ! 
	    PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                 !   
	    IF (PTN>=0.d0) THEN                             !
	     TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*       !
     1	 (1.5*dsin(SPI)*dsin(SPI)-0.5+((4*pi/5)**(1.0/2.0)*hh))*
     1     dcos(DC)  
     	    ENDIF                                           !
          IF (PTN<0.d0) THEN                              !
	     TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*       !
     1	 (1.5*dsin(SPI)*dsin(SPI)-0.5+((4*pi/5)**(1.0/2.0)*hh))*
     1    dcos(DC)         
	    ENDIF                                           !
	    ENDIF
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN      !  œ–Œ¬≈–≈ÕŒ
	    TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*dcos(SPI)* !
	1    dcos(SPI)*dcos(DC)                                 !
	    ENDIF                                              !
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN           !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                    !
		PTN=dsin(SPI)*dcos(SPI)                                     !
		IF (PTN>0.d0) THEN                                          !
	    TIDEGRS=TIDEGRS+2*D1/GE*AMPLW(IW)*HSM(JG)*dsin(SPI)*dcos(SPI)* !
     1	dcos(DC)                                                     !
	    ENDIF                                                        !    
          IF (PTN<0.d0) THEN                                           ! 
	    TIDEGRS=TIDEGRS-2*D1/GE*AMPLW(IW)*HSM(JG)*dsin(SPI)*dcos(SPI)* !
     1	dcos(DC)                                                     !
	    ENDIF                                                        !
	    ENDIF                                                        !
	  ENDIF 
        IF (KODSM==3) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                   ! 
	    PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                            !
	    IF (PTN>0.d0) THEN                                         !
	    TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*3.d0*dsin(SPI)*    !
     1	dcos(SPI)*dcos(DC)                                         ! 
	    ENDIF                                                      !
          IF (PTN<0.d0) THEN                                         !
	    TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*3.d0*dsin(SPI)*    !
     1	dcos(SPI)*dcos(DC)                                         !
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !œ–Œ¬≈–≈ÕŒ    
	    TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*dsin(2.d0*SPI)*    !
     1	dcos(DC)                                                   !
	    ENDIF                                                      !
          IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                !
		PTN=dsin(SPI)*dcos(SPI)
		l_str=0.00064                                 !
	    IF (PTN>0.d0) THEN                                      !
	    TIDEGRS=TIDEGRS+2*D1/GE*AMPLW(IW)*(HSM(JG)*dcos(2*SPI)-l_str)*  
     1	dcos(DC)                                                !
	    ENDIF                                                   !
          IF (PTN<0.d0) THEN                                      !
	    TIDEGRS=TIDEGRS-2*D1/GE*AMPLW(IW)*(HSM(JG)*dcos(2*SPI)-l_str)*  !
     1	dcos(DC)                                                ! 
	    ENDIF                                                   !
	    ENDIF                                                   !  
	  ENDIF 
        IF (KODSM==4) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	    TIDEGRS=TIDEGRS
	    ENDIF
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !œ–Œ¬≈–≈ÕŒ
	    TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*2*dcos(SPI)*dsin(DC) !
	    ENDIF                                                   !
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                !
		PTN=dsin(SPI)*dcos(SPI)                                 !
		IF (PTN>0.d0) THEN                                      ! 
	    TIDEGRS=TIDEGRS-2*D1/GE*AMPLW(IW)*HSM(JG)*dsin(SPI)*    !
     1	dsin(DC)                                                !
	    ENDIF                                                   !
          IF (PTN<0.d0) THEN                                      !
	    TIDEGRS=TIDEGRS+2*D1/GE*AMPLW(IW)*HSM(JG)*dsin(SPI)*    !
     1	dsin(DC)                                                !
	    ENDIF                                                   !
	    ENDIF                                                   !
	  ENDIF 
	ENDIF
	IF (DEGREE(IW)==3) THEN
        IF (KODSM==2) THEN
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN     !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                  !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)                   !
	    IF (PTN>0.d0) THEN                                        ! 
	    TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)* ! 
     1	HSM(JG)*dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)*dcos(DC)      !
	    ENDIF                                                     !
          IF (PTN<0.d0) THEN                                        !
	    TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)* ! 
     1	HSM(JG)*dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)*dcos(DC)      !
	    ENDIF                                                     !
	    ENDIF                                                     !
          IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     ! 
	    IF (PTN>0.d0) THEN                                    !
	    TIDEGRS=TIDEGRS+1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*  !
	1    dcos(SPI)*dcos(SPI)*dsin(SPI)*dcos(DC)                !
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !
	    TIDEGRS=TIDEGRS-1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)* !
	1    dcos(SPI)*dcos(SPI)*dsin(SPI)*dcos(DC)                !
	    ENDIF                                                 !
	    ENDIF                                                 !
          IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   !
          IF (PTN>0) THEN                                       !
	    TIDEGRS=TIDEGRS+(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)* !
*     1 (2.5*(dsin(SPI)**3)-1.5*dsin(SPI))*dcos(DC)
     1    (2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI))*dcos(DC) !
	    ENDIF                                                 !
          IF (PTN<0) THEN                                       !
	    TIDEGRS=TIDEGRS-(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)* !
*     1 (2.5*(dsin(SPI)**3)-1.5*dsin(SPI))*dcos(DC)
     1    (2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI))*dcos(DC) !
	    ENDIF                                                 !
	    ENDIF
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          TIDEGRS=TIDEGRS+D1/GE*AMPLW(IW)*HSM(JG)*(dcos(SPI)**3)*  !
     1	dcos(DC)                                              !
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          TIDEGRS=TIDEGRS-D1/GE*AMPLW(IW)*HSM(JG)*(dcos(SPI)**3)*  !
     1	dcos(DC)                                              !
		ENDIF		                                          ! 
	    ENDIF	                                              ! 	                                               
	  ENDIF
        IF (KODSM==3) THEN
          IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
          IF (PTN>0.d0) THEN                                    !
	    TIDEGRS=TIDEGRS+1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*  !
     1    dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*dcos(DC) !
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !
	    TIDEGRS=TIDEGRS-1.5*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*   !
     1    dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*dcos(DC)!
	    ENDIF                                                         !
	    ENDIF                                                         !
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
	    IF (PTN>0.d0) THEN		                              ! 
	    TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*  !
     1	HSM(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*  !
     2    dcos(SPI)+1)*dcos(DC)                                 ! 
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN		                              !
	    TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*  !
     1	HSM(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*  !
     2    dcos(SPI)+1)*dcos(DC)                                      ! 
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   ! 
          IF (PTN>0.d0) THEN                                    !
	    TIDEGRS=TIDEGRS+(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*    !
     1    (7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*dcos(DC) !
	    ENDIF                                                      !
          IF (PTN<0.d0) THEN                                         !
	    TIDEGRS=TIDEGRS-(5**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*    !
     1    (7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*dcos(DC) ! 
	    ENDIF                                                      !
          ENDIF
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          TIDEGRS=TIDEGRS-3*D1/GE*AMPLW(IW)*HSM(JG)*            !
     1	(dcos(SPI)**2)*dsin(SPI)*dcos(DC)                     !                         
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          TIDEGRS=TIDEGRS+3*D1/GE*AMPLW(IW)*HSM(JG)*            !
     1	(dcos(SPI)**2)*dsin(SPI)*dcos(DC)                     !                                           
		ENDIF		                                          ! 
	    ENDIF	          	                                  !                    
	  ENDIF
	  IF (KODSM==4) THEN
          IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
          IF (PTN>0.d0) THEN                                    ! 
	    TIDEGRS=TIDEGRS-3*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*  !
     1    dcos(SPI)*dsin(SPI)*dsin(DC)                          !
          ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !      
	    TIDEGRS=TIDEGRS+3*(3**(1.0/2.0))*D1/GE*AMPLW(IW)*HSM(JG)*  ! 
     1    dcos(SPI)*dsin(SPI)*dsin(DC)                          !
          ENDIF                                                 !
	    ENDIF                                                 !
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
	    IF (PTN>0) THEN	  	                                  !
	    TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*  !
     1	HSM(JG)*(5*dsin(SPI)*dsin(SPI)-1)*dsin(DC)                 !
	    ENDIF                                                      ! 
          IF (PTN<0) THEN	  	                                       !
	    TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/GE*AMPLW(IW)*  !
     1	HSM(JG)*(5*dsin(SPI)*dsin(SPI)-1)*dsin(DC)                 !
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	    TIDEGRS=TIDEGRS
	    ENDIF 
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          TIDEGRS=TIDEGRS-3*D1/GE*AMPLW(IW)*HSM(JG)*            !
     1	(dcos(SPI)**2)*dsin(DC)                               !                         
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          TIDEGRS=TIDEGRS+3*D1/GE*AMPLW(IW)*HSM(JG)*            !
     1	(dcos(SPI)**2)*dsin(DC)                               !                                           
		ENDIF		                                          ! 
	    ENDIF	   	 
	  ENDIF
	ENDIF
	IF (DEGREE(IW)<2 .or. DEGREE(IW)>3) THEN
      TIDEGRS=TIDEGRS
	endif
*                if (mod(jj,10).eq.1.and.iw.eq.900)
*                if (mod(jj,10).eq.1.and.jg.eq.9)
*    1               write (lp,"(i4,6f10.4)")
*    2                iw,tm/dvapi*24.d0,amplw(iw),bodyw(iw),
*    3                fazshift(jg)*57.29578,dc*57.29578
*    3                fazew(iw),freqw(iw),dc*57.29578
      
      IF (KODSM==5) THEN
	   IF (DEGREE(IW)==2) THEN
	     IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN              !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                   ! 
	    PTN=1.5*dsin(SPI)*dsin(SPI)-0.5                            !
	    IF (PTN>0.d0) THEN                                         !
	  TIDEGRS=TIDEGRS+D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*3.d0*dsin(SPI)*    !
     1	dcos(SPI)*dcos(DC)                                         ! 
	    ENDIF                                                      !
          IF (PTN<0.d0) THEN                                         !
	  TIDEGRS=TIDEGRS-D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*3.d0*dsin(SPI)*    !
     1	dcos(SPI)*dcos(DC)                                         !
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN              !œ–Œ¬≈–≈ÕŒ    
	  TIDEGRS=TIDEGRS-D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(2.d0*SPI)*    !
     1	dcos(DC)                                                   !
	    ENDIF                                                      !
          IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                !
		PTN=dsin(SPI)*dcos(SPI)
		l_str=0.d0                                 !
	    IF (PTN>0.d0) THEN                                      !
	    TIDEGRS=TIDEGRS+2*D1/(rspi*gspi)*AMPLW(IW)*(HSM(JG)*  
     1	dcos(2*SPI)-l_str)*dcos(DC)                                       !
	    ENDIF                                                   !
          IF (PTN<0.d0) THEN                                      !
	    TIDEGRS=TIDEGRS-2*D1/(rspi*gspi)*AMPLW(IW)*(HSM(JG)*  
     1	dcos(2*SPI)-l_str)*dcos(DC)                                                
	    ENDIF                                                   !
	    ENDIF                       
	       
	
	   endif
         IF (DEGREE(IW)==3) THEN
	    IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
          IF (PTN>0.d0) THEN                                    !
	 TIDEGRS=TIDEGRS+1.5*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1  HSM(JG)*dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*
     2  dcos(DC) !
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !
	    TIDEGRS=TIDEGRS-1.5*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*   !
     1 HSM(JG)*dcos(SPI)*(dcos(SPI)*dcos(SPI)-2*dsin(SPI)*dsin(SPI))*
     2 dcos(DC)!
	    ENDIF                                                         !
	    ENDIF                                                         !
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
	    IF (PTN>0.d0) THEN		                              ! 
	TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1	HSM(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*  !
     2    dcos(SPI)+1)*dcos(DC)                                 ! 
	    ENDIF                                                 !
          IF (PTN<0.d0) THEN		                              !
	TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1	HSM(JG)*dsin(SPI)*((-5)*dsin(SPI)*dsin(SPI)+10*dcos(SPI)*  !
     2    dcos(SPI)+1)*dcos(DC)                                      ! 
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN         !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=2.5*dsin(SPI)*dsin(SPI)*dsin(SPI)-1.5*dsin(SPI)   ! 
          IF (PTN>0.d0) THEN                                    !
	    TIDEGRS=TIDEGRS+(5**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*    !
     1    (7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*dcos(DC) !
	    ENDIF                                                      !
          IF (PTN<0.d0) THEN                                         !
	    TIDEGRS=TIDEGRS-(5**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*    !
     1    (7.5*dsin(SPI)*dsin(SPI)*dcos(SPI)-1.5*dcos(SPI))*dcos(DC) ! 
	    ENDIF                                                      !
          ENDIF
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          TIDEGRS=TIDEGRS-3*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*            !
     1	(dcos(SPI)**2)*dsin(SPI)*dcos(DC)                     !                         
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          TIDEGRS=TIDEGRS+3*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*            !
     1	(dcos(SPI)**2)*dsin(SPI)*dcos(DC)                     !                                           
		ENDIF		                                          ! 
	    ENDIF	          	    
	
	   endif
	endif
	
	IF (KODSM==6) THEN
	   IF (DEGREE(IW)==2) THEN
	     IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	    TIDEGRS=TIDEGRS
	    ENDIF
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN           !œ–Œ¬≈–≈ÕŒ
	    TIDEGRS=TIDEGRS-D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*2*dcos(SPI)*
     1		dsin(DC) !
	    ENDIF                                                   !
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN       !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                                !
		PTN=dsin(SPI)*dcos(SPI)                                 !
		IF (PTN>0.d0) THEN                                      ! 
	    TIDEGRS=TIDEGRS-2*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(SPI)*    !
     1	dsin(DC)                                                !
	    ENDIF                                                   !
          IF (PTN<0.d0) THEN                                      !
	    TIDEGRS=TIDEGRS+2*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*dsin(SPI)*    !
     1	dsin(DC)                                                !
	    ENDIF                                                   !
	    ENDIF              
	
	   endif
	   IF (DEGREE(IW)==3) THEN
	    IF (FAZS .GE. 1.719381 .AND. FAZS .LE. 2.182831) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*dcos(SPI)*dsin(SPI)                     !
          IF (PTN>0.d0) THEN                                    ! 
	TIDEGRS=TIDEGRS-3*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*  !
     1    dcos(SPI)*dsin(SPI)*dsin(DC)                          !
          ENDIF                                                 !
          IF (PTN<0.d0) THEN                                    !      
	TIDEGRS=TIDEGRS+3*(3**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*  ! 
     1    dcos(SPI)*dsin(SPI)*dsin(DC)                          !
          ENDIF                                                 !
	    ENDIF                                                 !
	    IF (FAZS .GE. 0.721300 .AND. FAZS .LE. 1.216400) THEN !œ–Œ¬≈–≈ÕŒ
	    PTN=0.d0                                              !
	    PTN=dcos(SPI)*(5*dsin(SPI)*dsin(SPI)-1)               !
	    IF (PTN>0) THEN	  	                                  !
	TIDEGRS=TIDEGRS-3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1	HSM(JG)*(5*dsin(SPI)*dsin(SPI)-1)*dsin(DC)                 !
	    ENDIF                                                      ! 
          IF (PTN<0) THEN	  	                                       !
	TIDEGRS=TIDEGRS+3*0.0625*(15**(1.0/2.0))*D1/(rspi*gspi)*AMPLW(IW)*  !
     1	HSM(JG)*(5*dsin(SPI)*dsin(SPI)-1)*dsin(DC)                 !
	    ENDIF                                                      !
	    ENDIF                                                      !
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	    TIDEGRS=TIDEGRS
	    ENDIF 
	    IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN !œ–Œ¬≈–≈ÕŒ
          PTN=0.d0                                              !
          PTN=dcos(SPI)**3                                      !
          IF (PTN>0) THEN                                       !
          TIDEGRS=TIDEGRS-3*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*            !
     1	(dcos(SPI)**2)*dsin(DC)                               !                         
	    ENDIF                                                 !
	    IF (PTN<0) THEN                                       ! 
          TIDEGRS=TIDEGRS+3*D1/(rspi*gspi)*AMPLW(IW)*HSM(JG)*            !
     1	(dcos(SPI)**2)*dsin(DC)                               !                                           
		ENDIF		                                          ! 
	    ENDIF	   	 
	
	   endif
	endif
	if (kodsm==7) then
	  IF (DEGREE(IW)==2) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
**	      if (spi .ge. -0.6154797 .and. spi .le. 0.6154797) then
**              TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dcos(dc)
**            else
	       TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
**            endif
	    endif
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc) 
	    endif
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	  endif
	  IF (DEGREE(IW)==3) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
          IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	  endif
	endif
	if (kodsm==8) then
**	 if (SPI .GE. -0.8903361 .AND. SPI .LE. 0.8903361) THEN
**	  IF (DEGREE(IW)==2) THEN
**            IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
**	        TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
**	      endif
**	  ENDIF
        
**       ELSE
          IF (DEGREE(IW)==2) THEN
            IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
	        TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	      endif
**	  ENDIF
        
	 ENDIF
	 
	    IF (DEGREE(IW)==2) THEN
	     IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	      TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	    
	  endif
	  IF (DEGREE(IW)==3) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	    
          IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN
           TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	    endif
	  endif
	
	endif
	if (kodsm==9) then
	  IF (DEGREE(IW)==2) THEN
	     IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
**	      TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
           TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dsin(dc)
	    endif
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
**	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
           TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dsin(dc)

	    endif
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
**	      if (spi .ge. 0) then
**	         TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
			 TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dsin(dc) 
**	      else
**	         TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dcos(dc)
**	TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dsin(dc)
**	      endif
	    endif
	  endif
	  IF (DEGREE(IW)==3) THEN
	    IF (FAZS .GE. 0.d0 .AND. FAZS .LE. 0.25) THEN
**	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
           TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dsin(dc) 
	    endif
	    IF (FAZS .GE. 0.7214 .AND. FAZS .LE. 1.2164) THEN
**	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dsin(dc)
	    endif
	    IF (FAZS .GE. 1.71 .AND. FAZS .LE. 2.19) THEN
**	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dsin(dc)
	    endif
          IF (FAZS .GE. 2.750000 .AND. FAZS .LE. 3.090000) THEN
**	     TIDEGRS=TIDEGRS+condef*AMPLW(IW)*HSM(JG)*dcos(dc)
	TIDEGRS=TIDEGRS-condef*AMPLW(IW)*HSM(JG)*dsin(dc)
	    endif
	  endif
	endif
          END DO
	IF(KODSM==2 .OR. KODSM==3 .OR. KODSM==4)
     1	 TIDEBODY=TIDEBODY+TIDEGRS*1000.d0
	IF(KODSM==5 .OR. KODSM==6)
     1	 TIDEBODY=TIDEBODY+TIDEGRS*1000000000.d0
	IF(KODSM==7 .OR. KODSM==8 .OR. KODSM==9)
     1	TIDEBODY=TIDEBODY+TIDEGRS 
      
*	ELSE
*          TIDEBODY = TIDEBODY + TIDEGR*AMPFACTOR(JG)
*	ENDIF
*                        write (lp,*) ' '
      
        END DO
        TIDE =(-1)* TIDEBODY
        tidebody=tide
        IF (OCNOUT.EQ.'Y') THEN
          DO  JG=1,NWOCN
            IW = NUMROCN(JG)
            DC = FREQW(IW)*TM + FAZEW(IW) + FAZOCN(JG)   ! wave phase
            TIDEOCN = TIDEOCN + dcos(DC)*AMPOCN(JG)
*                if (mod(jj,10).eq.1.and.iw.eq.900) write
*    1               (lp,"(i4,6f10.4)") iw,tm/dvapi*24.d0,
*    2                dc*57.29578
          END DO
          TIDE = TIDE + TIDEOCN
        END IF
*        IF (COMP.EQ.'1')  TIDE = -TIDE
        TOUT = (TIM-TIM0) / 86400 000.d0
        CMOM = CMOM(1:4)//CMOM(6:14)//CMOM(16:17)
	
        IF (OCNOUT.EQ.'Y') THEN
          WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE,TIDEBODY,TIDEOCN
        ELSE
	    
          WRITE (MOUT,"(A15,3(1X,F10.4))")  CMOM,TIDE
        END IF
	
	endif
**      IF (mod(JJ,60).EQ.1)
**     1      CALL SARDTIME (JJ,IXS1,IYS1,IYC,IXSIZE,IYSIZE,KOLOR,
*                --------
**     2                     YPERONEI,XPERONEJ,
**     3                     IDUMMY4,CHART,TIM,IXTEXT,IYTIM)
      END DO
	
**      CALL SARDTIME (NRES,IXS1,IYS1,IYC,IXSIZE,IYSIZE,KOLOR,
*          --------
**     1               YPERONEI,XPERONEJ,IDUMMY4,CHART,TIM,IXTEXT,IYTIM)
      WRITE  (MOUT,"('99999999')")
      WRITE  (MOUT,"('88888888')")
      ENDFILE(MOUT)
      CLOSE  (MOUT)
*     -----
      ENDFILE(LP)
      CLOSE  (LP)
	CLOSE(MGRW)
	close(4,status='delete')
	close(mg,status='delete')
	close(mgr,status='delete')
	close(mp,status='delete')
	close(aw,status='delete')
	close(aws,status='delete')
	close(mppr,status='delete')
	CLOSE(MGRWW,STATUS='DELETE')
*     -----
      IF (OCNOUT.EQ.'Y')
     1 DEALLOCATE (NAMEWAV, NUMROCN, FAZOCN, AMPOCN, STAT=IERR)
*      """"""""""
      DEALLOCATE (NAMEGR, N2, N1, FAZSHIFT, AMPFACTOR, STAT=IERR)
*     """"""""""
     1
***      CALL ENDPRG (PRGNAM)
*          ------
      END

      SUBROUTINE BEGIN (PRGNAM,FILNAM,FILINI,
*     ================
     1                  PUNKT,SIROTA,DOLGOT,HEIGHT,OCNOUT,
     2                  CMOMINIT,DLIT,STEP,NRES,
     3                  MAXGR,NGR,MAXOCN,NWOCN,
     4                  IFH,IYC,FULLPATH,LENPATH,MGRW,MOUT,LP,KODSM)
      USE MSFLIB
      Implicit none
	INTEGER*1       KOD
	INTEGER*1     KODSM
      INTEGER*2     IFH, IYC,  NSYM, NECHO/7/,
     1              IPOPIT, JPOPIT, LIMPOPIT/12/, k10/10/
      INTEGER*4     NRES, MAXGR, NGR, MAXOCN, NWOCN, LENPATH,
     1              MGRW, MOUT, LP,
     2              INITIM(4), ITIM(4), KANAL/22/, ISTEP, KSTEP, IERR,
     3              M, L0/0/, LMIN1/-1/, L2/2/, L5/5/,
     4              L16/16/, L20/20/, L21/21/, L70/70/, L192/192/
      REAL*8        SIROTA, DOLGOT, DLIT, STEP
      REAL*4        HEIGHT
      CHARACTER*1   OCNOUT, NENADO(1)/' '/
      CHARACTER*2   VALIDYN/'YN'/
      CHARACTER*3   EXTGRW/'GRW'/
      CHARACTER*5   RDI/'READ'/, WRI/'WRITE'/, CHERR/'ERROR'/
      CHARACTER*6   FORMAF/'FORM'/, SUFPRN/'.prn'/
      CHARACTER*21  CMOMINIT
      CHARACTER*12  PUNKT
      CHARACTER*48  FILNAM(4), FILINI, ARGUM/' '/, SUFFIX
      CHARACTER*260 FULLPATH
      CHARACTER*24  PRGNAM,  IDENT/'BODY Only'/
      CHARACTER*26  VOPROS/'Configuration File:'/,
     1              ONCEMORE/'ERROR: Once more please'/
      CHARACTER*70  LINE
      CHARACTER*78  ZAGLAV
     1             /'COMPUTATION OF TIDAL "G" CORRECTION AS IN ETERNA'/
      CHARACTER*192 NAMES, PARMS
      CHARACTER*70  ECHO [Allocatable](:)
      CHARACTER*36  TITUL/'P R O L E T              2011.02          '/
*Z    LOGICAL*4     DES
      LOGICAL*4     EDITLI(12), EXITLI, ERROR
      DATA          EDITLI/12*.TRUE./

      READ (CMOMINIT,"(I4,2(1X,2I2))")  INITIM
      EDITLI(10) = .FALSE.
      ISTEP = STEP
**      CALL OPENINI (FILINI,ARGUM,NSYM,TITUL,ZAGLAV,L20,L21,L0,NENADO,
*          -------
**     1              IYC,IFH,FULLPATH,LENPATH,VOPROS,KANAL)
	OPEN (KANAL, FILE='PROLET.INI')
      READ (KANAL,25,IOSTAT=IERR)  FILNAM,
     1                PUNKT,SIROTA,DOLGOT,HEIGHT,
     2                INITIM,DLIT,ISTEP,OCNOUT,KOD
   25 FORMAT ( 4(A48/), A12,F12.5,F12.5,1X,F6.0/
     1        I4,3(1X,I2.2),1X,F5.0,1X,I5,A2,1X,I1)
	
	KODSM=KOD
	
      IF (IERR.GT.0)  CALL STOPREAD (CHERR,FILINI,LMIN1)
*                          --------
      IF (INITIM(1).LT.100)  INITIM(1) = INITIM(1)+2000-INITIM(1)/50*100

      ALLOCATE (ECHO(NECHO), STAT=IERR)
*     """"""""
      IF (IERR.NE.0)  CALL STOPMEMO ()
*                          --------
      ECHO = ' '    ! All together

      DO  JPOPIT=1,LIMPOPIT
        IYC = 10
        CALL CLEADOWN (IYC)
*            --------
        ERROR  = .FALSE.
        EDITLI = .TRUE.

*                  Point NAME and Its Coordinates                 MENU 1.
**        CALL PUNCOO (PUNKT,SIROTA,DOLGOT,HEIGHT,
*            ------
**     1               NAMES,PARMS,EDITLI,ZAGLAV,LINE)

*          WHAT TO COMPUTE?                                       MENU 2.

        ZAGLAV    = 'MOMENTS. Ouput of OCEAN TIDE'
        EDITLI(4) = .FALSE.
        WRITE (NAMES,"(12A16)")
     1    'From  yyyy:mm:dd', 'DURATION,  days', 'STEP,  minutes', ' ',
     2    'OCEAN Tide',       'MODEL: ???????',  'MASS Correction',
     3    'A-ZONE:  Radius',  'A-ZONE:  Points'
        ERROR = .FALSE.
        DO  IPOPIT=1,LIMPOPIT
          IF (.NOT.ERROR)  LINE = ' '
          ERROR = .FALSE.

          WRITE (PARMS,109)  INITIM,DLIT,ISTEP,OCNOUT
  109     FORMAT (BN, I4.4,3I3.2,3X, F9.3,7X, I6,10X, 16X, A1)

**          CALL GETPARMS (L5,ZAGLAV,NAMES,PARMS,EDITLI,LINE,PRGNAM,L2)
*              --------
          CALL CAPLET (L192,PARMS)
*              ------
          CALL ADDPOINT (L16,PARMS(17:32))
*              --------
          CALL INTERFIX (PARMS(1:16))
*              --------
          READ (PARMS,109,IOSTAT=IERR) INITIM,DLIT,ISTEP,OCNOUT
          IF (IERR.GT.0) THEN
            ERROR = .TRUE.
            LINE  = ONCEMORE
            CYCLE
          END IF

          INITIM = iabs(INITIM)  ! All together
          DLIT   = dabs(DLIT)
          ISTEP  = iabs(ISTEP)
          IF (ISTEP.EQ.0) THEN
            ERROR = .TRUE.
            LINE  = NAMES(113:128)//' =0 replaced by 60'
            ISTEP = 60
            CYCLE
          END IF
          KSTEP     = ISTEP
          IF (KSTEP.GT.1440) THEN
            KSTEP = KSTEP/1440*1440
          ELSE
            DO WHILE (mod(1440,KSTEP).NE.0)
              KSTEP = KSTEP + 1
            END DO
          END IF
          IF (KSTEP.NE.ISTEP) THEN
            ERROR = .TRUE.
            WRITE (LINE,"('STEP',I6,'  replaced by',I6)") ISTEP,KSTEP
            ISTEP = KSTEP
            CYCLE
          END IF
          CALL ABCHECK (OCNOUT,NAMES(65:80),L2,VALIDYN,LINE,ERROR)
*              -------
          IF (.NOT.ERROR)  EXIT
        END DO

        WRITE (ECHO(1),"('POINT',A36)")         PUNKT
        WRITE (ECHO(2),"('Latitude',F29.5)")    SIROTA
        WRITE (ECHO(3),"('Longitude',F28.5)")   DOLGOT
        WRITE (ECHO(4),"('HEIGHT',F27.1,' m')") HEIGHT

        CALL TIMTILL (INITIM,DLIT,ITIM)
*            -------  ----------> <---
        WRITE (ECHO(5),
     1		"('Duration (yyyy mmdd hh)',I6,1X,2I2.2,I3.2,' -->',
     2                       I5.4,1X,2I2.2,I3.2)")      INITIM,ITIM
        WRITE (ECHO(6),"('NUMBER of DAYS and STEP',F11.2,I8,' min.')")
     1                                                  DLIT,ISTEP
        WRITE (ECHO(7),"('Output: Ocean Loading Tide',A6)") OCNOUT
        DO  M=1,NECHO
          CALL INS0 (L70,ECHO(M))
*              ----
          CALL WRGTXT (k10,IYC,IFH,L70,ECHO(M))
*              ------
        END DO
        IF (.NOT.ERROR.AND.EXITLI())  EXIT
*                          ------
      END DO

      IF (ERROR)  STOP '**** Invalid parameters ****'

      STEP = ISTEP*60 000.d0    ! msec
      WRITE (CMOMINIT,"(I4,2(1X,2I2.2))")  INITIM
      NRES = dnint(DLIT*86400 000.d0 /STEP) + 1
*                           write (*,*) 'CMOMINIT=',CMOMINIT

* Waves:
      VOPROS = 'INPUT  Wave Groups :'
**      CALL OPFILE (MGRW,FILNAM(1),EXTGRW,VOPROS,FORMAF,
*          ------
**     1             RDI,L0,FULLPATH,LENPATH)
	OPEN (MGRW, FILE='PROLET.GRW')

* Results:
*     VOPROS = 'OUTPUT: Tidal effect:'
*     CALL OPFILE (MOUT,FILNAM(3),EXTDAT,VOPROS,FORMAF,
*          ------
*    1             WRI,L0,FULLPATH,LENPATH)
      ARGUM = PUNKT
      CALL SMALET (L5,ARGUM(2:6))
*          ------
      IF (ARGUM(2:2).EQ.' ')  ARGUM(2:2) = '_'
      IF (ARGUM(3:3).EQ.' ')  ARGUM(3:3) = '_'
      IF (ARGUM(4:4).EQ.' ')  ARGUM(4:4) = '_'
      IF (ARGUM(5:5).EQ.' ')  ARGUM(5:5) = '_'
      WRITE (FILNAM(3),"(A5,'_',3I2.2,'.dat')")
     1   ARGUM,mod(INITIM(1),100),INITIM(2),INITIM(3)
**      OPEN (MOUT,FILE=FULLPATH(1:LENPATH)//FILNAM(3),ACTION='WRITE')
**	OPEN (MOUT, FILE='\ATLANTIDA31\ATLANTIDA31\RESULTS.DAT',
	OPEN (MOUT, FILE='RESULTS.DAT', 
	1            ACTION='WRITE') 
*     ----
      IF (OCNOUT.EQ.'Y')  IDENT = 'BODY + OCEAN'
      CALL WRDATTIM (IDENT,-MOUT)
*          --------
      if (kodsm==2) then
	  WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT on the vertical displacement,
     2  mm' 
	  else
	   if (kodsm==3) then
	    WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT on the SN displacement,
     2  mm' 
	     else
	       if (kodsm==4) then
	         WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT on the WN displacement,
     2  mm' 
	        else
	           if (kodsm==5) then
	             WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT on the SN tilt,
     2  nrad'
                   else
				   if (kodsm==6) then
				     WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT on the WE tilt,
     2  nrad' 
                    else
				   if (kodsm==7) then
				     WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT Gorizontal deformation XX,  
     2  nanostrain' 
                    else
				   if (kodsm==8) then
				     WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT Gorizontal deformation YY,  
     2  nanostrain' 
                    else
				   if (kodsm==9) then
				     WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT Shear deformation,  
     2  nanostrain' 
					 ELSE  
      WRITE (MOUT,*) 'PROLET (after Wenzel):',
     1               '  Tidal EFFECT on the Gravity, nm/s**2'
	 endif
	endif
	endif
	endif
	endif
	endif
	endif
	endif
      WRITE (MOUT,"(/(A71))") ECHO

* Filename for MESSAGES:
      FILNAM(4) = SUFFIX (FILNAM(3),SUFPRN)
*                 ------
*     CALL OPENFL (FILNAM(4),WRI,FULLPATH,LENPATH,LP)

**      OPEN (LP,FILE=FULLPATH(1:LENPATH)//FILNAM(4),ACTION='WRITE')
**      OPEN(LP, FILE='\ATLANTIDA31\ATLANTIDA31\RESULTS.PRN', 
	OPEN(LP, FILE='RESULTS.PRN',
	1         ACTION='WRITE')
*     ----
      WRITE (LP,"(A71)")   ECHO
      WRITE (LP,"(/' INPUT <--- Wave Groups: ',A49)")  FILNAM(1)
      WRITE (LP,"( 'OUTPUT ---> Tidal EFFECT:',A49/)")  FILNAM(3)

      DEALLOCATE (ECHO, STAT=IERR)
*     """"""""""
      CLOSE (KANAL,STATUS='DELETE')
      
      CALL OPENFL (FILINI,WRI,FULLPATH,LENPATH,KANAL)
*          ------
      WRITE (KANAL,25) FILNAM,
     1                 PUNKT,SIROTA,DOLGOT,HEIGHT,
     2                 INITIM,DLIT,ISTEP,OCNOUT,KOD
      CLOSE (KANAL)
*     -----
      IYC = 0
      CALL CLEADOWN (IYC)
*          --------
      ISTEP = ISTEP*60               ! sec
      STEP  = ISTEP*1000.d0          ! millisec
      CALL READGRWOPIS (FILNAM(1),MAXGR,NGR,LINE,MGRW,MOUT)
           IF (OCNOUT.EQ.'Y')
     &CALL READGRWOPIS (FILNAM(1),MAXOCN,NWOCN,LINE,MGRW,-MOUT)
*          -----------  ---------------> <---   rab --------->	
      RETURN
      END

      SUBROUTINE INLISP (FILNAM,IYC,NW,AMPLW,AMPLW1,FREQW,BODYW,FAZSM,
*     =================
     1                    NGR,NAMEGR,AMPFACTOR,FAZSHIFT,N1,N2,
     3  fazshift1,NWOCN,NAMEWAV,AMPOCN,FAZOCN,NUMROCN,hsq,
     4  CUNIT,MGRW,MOUT,LP,HSM,mp,ioss,mgr,AMPFACTOROC,FAZSHIFTOC,kodsm)
**     4                   CUNIT,MGRW,MOUT,LP,HSM)
* NGR     - Number of wave groups
* AMPFACTOR - Delta-factors 
* FAZSHIFT  - Phase shifts
* N1,N2     - Order numbers "From'-"To"
* NWOCN   - Number of waves to compute OCL effect
* NAMEWAV -   Names waves
* AMPOCN  -   Amplitudes
* FAZOCN  -   Phase shifts
* NUMROCN -   Order numbers
      USE MSFLIB
      Implicit none
      TYPE (rccoord) CURPOS
	integer*1     kodsm
      INTEGER*4     NW, NGR, NWOCN, mp,mgr,
     1              MGRW, MOUT, LP,  JGR/1/, IW, JL/1/, IDUMMY4, IERR,
     2              LMIN1/-1/, L64/64/, L100/100/
      INTEGER*2     IYC, N1(NGR), N2(NGR), NUMROCN(NWOCN), NTXT,
     1              NLST, NT1/1/, NT2/1200/, ioss,
     2              IFH/18/, IROW/5/, ICOL/1/, ISTRIPTAMU(4,3)
      REAL*8 AMPFACTOR(NGR), FAZSHIFT(NGR),AMPFACJ, FAZJ,FAZSHIFT1(NGR),
     1 AMPOCN(NWOCN), FAZOCN(NWOCN),AMPFACTOROC(NGR),FAZSHIFTOC(NGR),
     2              DAM(1), BOD(1), FREQ[Allocatable](:),        ! Ngr
*                   DAM and BOD are need only for interface to MAINWAVE
*                   (ETERNA uses them as arrays)
     3 AMPLW1(NW),AMPLW(NW), FREQW(NW), BODYW(NW),FAZSM(NW),HSM(NW),hsq,
     4              FREQSTA, FREQFIN, RADIAN/57.295779513082320d0/
	CHARACTER*1   RIGID/'R'/
      CHARACTER*5   CHEOF/'-EOF-'/
      CHARACTER*8   CUNIT
      CHARACTER*(*) FILNAM
      CHARACTER*6   NAMEGR(NGR), NAMEWAV(NWOCN)
      CHARACTER*60  TXTGR[Allocatable](:)                       ! Ngr
      CHARACTER*64  LIST[Allocatable](:)                       ! Ngr+NwOCN+3
      LOGICAL*4     FREQLI/.TRUE./, TAKEN [Allocatable](:)       ! Nw
      CHARACTER*80  LINE/' '/,LINE1/' '/
      DATA          ISTRIPTAMU/1, 6,3,0,  8,17,10,12, 19,64,21,0/
* LIST(2) = 'NAME    from-to   from-to     FACTOR    SHIFT '
*            123456789 123456789 123456789 123456789 1234
*            .MM... 1038-1090  020-046     1.16000 -180.000

      NTXT = NGR  + NWOCN
      NLST = NTXT + 4
      ALLOCATE(TXTGR(NTXT), TAKEN(NW), FREQ(NGR), LIST(NLST), STAT=IERR)
*     """"""""
      IF (IERR.NE.0)  CALL STOPMEMO ()
*                          --------
      AMPFACTOR = 1.d0         ! alltogether
      FAZSHIFT  = 0.d0         ! alltogether
	fazshift1=0.d0
      TXTGR(1)  = 'TOTAL     1 1200    1 505    1.0000    0.0000'

*|NAME    NT1  NT2  NC1 NC2    DELTA      FAZE
*|Q1      282  424  129 193   1.0000     0.000
*|O1      425  482  194 219   1.0000     0.000
*|123456789 123456789 123456789 123456789 123456
**      IF (NWOCN.GT.0) THEN
        REWIND (MGRW)
*       ------
      
        DO  WHILE (LINE(1:4).NE.'C***'.AND.LINE(1:4).NE.'—***')   ! lat/rus
          READ (MGRW,"(A4)")  LINE
      
	
**          IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
*                               --------
        END DO
        READ (MGRW,"(A)",IOSTAT=IERR)
**      END IF

*                             BODY
*                          ~~~~~~~~~~
      
      
	
	DO JGR=1,NGR
        READ (MGRW,"(A60)",IOSTAT=IERR)  TXTGR(JGR)
	LINE1=TXTGR(JGR)
	READ(LINE1(36:42),'(F10.6)') HSM(JGR)
        
*                          write (*,*) jgr,'|',txtgr(jgr)
        IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
*                             --------
      END DO
      
      NT1 = -1
      WRITE (MOUT,"(I5)") NGR
      WRITE (MOUT,"(A60)") (TXTGR(JGR),JGR=1,NGR)
      WRITE (LP,  "(A60)") (TXTGR(JGR),JGR=1,NGR)
	
      WRITE (LP,  *) ' '
      WRITE (MOUT,*) ' '
*             write (*,"(a60)")  (txtgr(jgr),jgr=1,ngr)

**      call settextposition (IROW,ICOL,CURPOS)
      LIST(1) = 'GROUP    TAMURA    AMPLIT.   PHASE'
      LIST(2) = 'NAME    from-to    FACTOR    SHIFT'
*                123456789 123456789 123456789 12345
*                .MM... 1038-1090  1.16000 -180.000

      IYC = 100
**      CALL CLEADOWN (IYC)
*          --------
      ICOL = 1
      IROW = 7
      call settextposition (IROW,ICOL,CURPOS)

      IF (NGR.EQ.0) THEN
        NGR = 1
        NAMEGR(1)    = 'TOTAL'
        AMPFACTOR(1) = 1.16
        FAZSHIFT(1)  = 0.0
      END IF
      
	if (kodsm==0) then
      DO  JGR=1,NGR
	LINE=TXTGR(JGR)
        CALL FREQNUMBR (FILNAM,JL,TXTGR(JGR),NW,FREQW,JGR,
*            ---------  -------------------------------->
     1                  AMPFACJ,FAZJ,NAMEGR(JGR),
*                       <-----------------------
     2                  FREQSTA,FREQFIN,N1(JGR),N2(JGR),LP)
*                       <------------------------------ ->
        NT1 = N1(JGR)
        NT2 = N2(JGR)
*                                       write (*,*) jgr,n1(jgr),n2(jgr)
        AMPFACTOR(JGR) = AMPFACJ
        FAZSHIFT(JGR)  = FAZJ
        FAZSM(JGR)=FREQSTA
        AMPFACTOROC(JGR) = AMPFACJ
        FAZSHIFTOC(JGR)  = FAZJ
	
* SEARCH for RIGID Earth tide amplitude DAM, frequency FREQ
*        of the main wave in the group
* CHECK of an OVERLAP
        TAKEN = .FALSE.      ! All together
        CALL MAINWAVE (NW,AMPLW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,CUNIT,
*            --------  ------------------------------------->
     1                 JGR,NAMEGR(JGR),AMPFACTOR(JGR),FAZSHIFT(JGR),
*                      ------------------------------------------->
     2                 FREQLI,FREQSTA,FREQFIN,N1(JGR),N2(JGR),
*                      ------------------------------------->
     3        DAM(1),FREQ(JGR),BOD(1),LINE,LP,mp, IOSS,kodsm,mgr)
**     3                 DAM(1),FREQ(JGR),BOD(1),LINE,LP)

*                      <---------------------- ------>
        WRITE (LIST(JGR+2),"(A7,I5,'-',I4,F9.5,F10.4)")
     1         NAMEGR(JGR),NT1,NT2,AMPFACTOROC(JGR),FAZSHIFTOC(JGR)
        LIST(JGR+2)(14:17) = adjustl(LIST(JGR+2)(14:17))
        IF (NT1.EQ.-1)  LIST (JGR+2)(8:17)  = ' '     ! blank field TAMU
        FAZSHIFTOC(JGR)  = FAZSHIFTOC(JGR) / RADIAN
      END DO
      CALL WRGSTRIP (NGR+2,LIST,L64,IYC,IFH,ISTRIPTAMU,L100)
*          --------
      else
      DO  JGR=1,NGR
	LINE=TXTGR(JGR)
        CALL FREQNUMBR (FILNAM,JL,TXTGR(JGR),NW,FREQW,JGR,
*            ---------  -------------------------------->
     1                  AMPFACJ,FAZJ,NAMEGR(JGR),
*                       <-----------------------
     2                  FREQSTA,FREQFIN,N1(JGR),N2(JGR),LP)
*                       <------------------------------ ->
        NT1 = N1(JGR)
        NT2 = N2(JGR)
*                                       write (*,*) jgr,n1(jgr),n2(jgr)
        AMPFACTOR(JGR) = AMPFACJ
        FAZSHIFT(JGR)  = FAZJ
        FAZSM(JGR)=FREQSTA
        FAZSHIFT1(JGR)  = FAZJ
	
* SEARCH for RIGID Earth tide amplitude DAM, frequency FREQ
*        of the main wave in the group
* CHECK of an OVERLAP
        TAKEN = .FALSE.      ! All together
	
        CALL MAINWAVE (NW,AMPLW,AMPLW1,FREQW,BODYW,TAKEN,RIGID,CUNIT,
*            --------  ------------------------------------->
     1                 JGR,NAMEGR(JGR),AMPFACTOR(JGR),FAZSHIFT(JGR),
*                      ------------------------------------------->
     2                 FREQLI,FREQSTA,FREQFIN,N1(JGR),N2(JGR),
*                      ------------------------------------->
     3       DAM(1),FREQ(JGR),BOD(1),LINE,LP,mp, IOSS,kodsm,mgr)
*                      <---------------------- ------>
        WRITE (LIST(JGR+2),"(A7,I5,'-',I4,F9.5,F10.4)")
     1         NAMEGR(JGR),NT1,NT2,AMPFACTOR(JGR),FAZSHIFT(JGR)
        LIST(JGR+2)(14:17) = adjustl(LIST(JGR+2)(14:17))
        IF (NT1.EQ.-1)  LIST (JGR+2)(8:17)  = ' '     ! blank field TAMU
        FAZSHIFT(JGR)  = FAZSHIFT(JGR) / RADIAN
      END DO
      CALL WRGSTRIP (NGR+2,LIST,L64,IYC,IFH,ISTRIPTAMU,L100)
*          --------
	endif
*                             OCEAN
*                          ~~~~~~~~~~~
      IF (NWOCN.GT.0) THEN
        LINE = ' '
        DO
          READ  (MGRW,"(A70)",IOSTAT=IERR)  LINE
          IF (IERR.EQ.-1)  CALL STOPREAD (CHEOF,FILNAM,LMIN1)
*                               --------
          IF (LINE(1:4).EQ.'C***'.OR.LINE(1:4).EQ.'—***')  EXIT  ! lat/rus
          WRITE (MOUT,"(A70)",IOSTAT=IERR)  LINE
        END DO
        READ (MGRW,"(A)",IOSTAT=IERR)
        WRITE (MOUT,"(I5)")  NWOCN

        LIST(NGR+3) = ' '
        LIST(NGR+4) = ' OCEAN'
        IYC = IYC + IFH*(NGR+2)
	
        DO  IW=1,NWOCN
          READ  (MGRW,"(A11,2F10.6)")  LINE,AMPOCN(IW),FAZOCN(IW)
          
          WRITE (MOUT,"(A11,2F12.6)")  LINE,AMPOCN(IW),FAZOCN(IW)
          LINE = adjustl(LINE)
          NAMEWAV(IW) = LINE(1:4)
	
*                write (lp,*) jgr,'|',namegr(jgr),'|',ampfacj,fazj
          CALL NAMENUMR (NAMEWAV(IW),NUMROCN(IW),LP)
*              --------
*                write(lp,*) jgr,' |',namegr(jgr),'| nt1-nt2',nt1,nt2
          WRITE (LIST(IW+NGR+4),"(A7,I7,3X,F9.5,F10.4)")
     1                  NAMEWAV(IW),NUMROCN(IW),AMPOCN(IW),FAZOCN(IW)
          FAZOCN(IW)  = FAZOCN(IW) / RADIAN
          CALL WRGSTRIP (IW+2,LIST(NGR+3),L64,IYC,IFH,ISTRIPTAMU,L100)
*              --------
        END DO
      END IF

**      IDUMMY4 = messageboxqq ('Tidal parameters OK?'C, ' 'C,
**     1          MB$OKCANCEL.OR.MB$DEFBUTTON1)
**      IF (IDUMMY4.EQ.MB$IDCANCEL)  CALL STOPUSER ()
*                                       --------
      DEALLOCATE (LIST, FREQ, TAKEN, TXTGR, STAT=IERR)
*     """"""""""
*      CLOSE (MGRW)
*     -----
      RETURN
      END
** ================ ËÁ ˝ÚÓ„Ó ·ÎÓÍ‡ Ù‡ÈÎ˚ ÒÍÓÔËÓ‚‡Ì˚
      Include 'e:\prolet2014\Selena\Eterna\ECOF30.For'
      Include 'e:\prolet2014\Selena\Eterna\EPOT30T.For'
      Include 'e:\prolet2014\Selena\Eterna\ETASTET.For'
      Include 'e:\prolet2014\Selena\Eterna\ETLOVE.For'
      Include 'e:\prolet2014\Selena\Eterna\FREQNUMB.For'
      Include 'e:\prolet2014\Selena\Eterna\GEODESY.For'
**      Include 'C:\prolet2014\Selena\Eternaold\MAINWAVE.For'
      Include 'e:\prolet2014\Selena\Eterna\MAINWAVE.For'
      Include 'e:\prolet2014\Selena\Eterna\NAMENUMR.For'
      Include 'e:\prolet2014\Selena\Eterna\OPEWAV.For'
      Include 'e:\prolet2014\Selena\Eterna\READGRW.For'
      Include 'e:\prolet2014\Selena\Eterna\UTC2TDT.For'
** ================ ËÁ ˝ÚÓ„Ó ·ÎÓÍ‡ Ù‡ÈÎ˚ ÒÍÓÔËÓ‚‡Ì˚	  
	  
      Include 'e:\prolet2014\Mylib32\ABCHECK.For'
      Include 'e:\prolet2014\Mylib32\ADDPOINT.For'
      Include 'e:\prolet2014\Mylib32\CAPLET.For'
      Include 'e:\prolet2014\Mylib32\CHTIM.For'
      Include 'e:\prolet2014\Mylib32\CLEAKBD.For'
      Include 'e:\prolet2014\Mylib32\CMOMJDAY.For'
      Include 'e:\prolet2014\Mylib32\COUNTLIN.For'
      Include 'e:\prolet2014\Mylib32\CWR.For'
      Include 'e:\prolet2014\Mylib32\DELAY.For'
      Include 'e:\prolet2014\Mylib32\ENDPRG.For'
      Include 'e:\prolet2014\Mylib32\ERRMOMEN.For'
      Include 'e:\prolet2014\Mylib32\FILEGDE.For'
      Include 'e:\prolet2014\Mylib32\FRMCOO.For'
      Include 'e:\prolet2014\Mylib32\FRMMOM.For'
      Include 'e:\prolet2014\Mylib32\GET_EXT.For'
      Include 'e:\prolet2014\Mylib32\GETPRGNM.For'
      Include 'e:\prolet2014\Mylib32\GETTIM0.For'
      Include 'e:\prolet2014\Mylib32\INS0.For'
      Include 'e:\prolet2014\Mylib32\INTERFIX.For'
      Include 'e:\prolet2014\Mylib32\JD1945.For'
      Include 'e:\prolet2014\Mylib32\MAGMOM.For'
      Include 'e:\prolet2014\Mylib32\MAKGRF.For'
      Include 'e:\prolet2014\Mylib32\MASFMT.For'
      Include 'e:\prolet2014\Mylib32\MESMOM.For'
*     Include 'c:\Mylib32\MOMREDT.For'
      Include 'e:\prolet2014\Mylib32\OPENINI.For'
*     Include 'c:\Mylib32\OPISFF.For'
      Include 'e:\prolet2014\Mylib32\OUTMOM.For'
      Include 'e:\prolet2014\Mylib32\PYTHAGOR.For'
      Include 'e:\prolet2014\Mylib32\PUNCOO.For'
      Include 'e:\prolet2014\Mylib32\RDKEY.For'
      Include 'e:\prolet2014\Mylib32\REDATE.For'
      Include 'e:\prolet2014\Mylib32\TIMCH.For'
      Include 'e:\prolet2014\Mylib32\SMALET.For'
      Include 'e:\prolet2014\Mylib32\STOPMEMO.For'
      Include 'e:\prolet2014\Mylib32\STOPREAD.For'
      Include 'e:\prolet2014\Mylib32\STRIKE.For'
      Include 'e:\prolet2014\Mylib32\SUFFIX.For'
      Include 'e:\prolet2014\Mylib32\TIMTILL.For'
      Include 'e:\prolet2014\Mylib32\WRDATTIM.For'

      Include 'e:\prolet2014\MylibWin\BEGINTIW.For'
      Include 'e:\prolet2014\MylibWin\CLEADOWN.For'
      Include 'e:\prolet2014\MylibWin\EXITLIW.For'
      Include 'e:\prolet2014\MylibWin\FNAME12.For'
      Include 'e:\prolet2014\MylibWin\GETPAREX.For'
      Include 'e:\prolet2014\MylibWin\HELPW.For'
      Include 'e:\prolet2014\MylibWin\MUSICS.For'
      Include 'e:\prolet2014\MylibWin\MYKOLORS.For'
      Include 'e:\prolet2014\MylibWin\OPENFL.For'
      Include 'e:\prolet2014\MylibWin\OPTXTWIN.For'
      Include 'e:\prolet2014\MylibWin\OPFILEBR.For'
      Include 'e:\prolet2014\MylibWin\OPWINDOW.For'
      Include 'e:\prolet2014\MylibWin\RAZDVIG.For'
      Include 'e:\prolet2014\MylibWin\RDMASKW.For'
      Include 'e:\prolet2014\MylibWin\READLINW.For'
      Include 'e:\prolet2014\MylibWin\SARDELKA.For'
      Include 'e:\prolet2014\MylibWin\SARDTIME.For'
      Include 'e:\prolet2014\MylibWin\STOPUSER.For'
      Include 'e:\prolet2014\MylibWin\WRGSTRIP.For'
      Include 'e:\prolet2014\MylibWin\WRGTXT.For'
      Include 'e:\prolet2014\MylibWin\WRNUMBER.For'
