CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      PROGRAM MAIN
C***********************************************************************
	INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C***********************************************************************
	CALL DEFLT
	CALL KPROB
      CALL GRID
      CALL SETUP1
      CALL BEGIN 
	CALL DENSE
      CALL UPDATE
	CALL OUTPUT
      DO 10 ISTEP=1,NSTPS
		CALL GTIME
		TIME=TIME+DT
		CALL TIMITR
		IF(IMP.EQ.1)CALL BOUND
		CALL OUTPUTT
 10   CONTINUE
C     
      STOP
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE TIMITR
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C     
	DO 11 ITER=1,NREPT
         CALL BOUND
         CALL SETUP2 
         CALL OUTPUT
		IF(KSTOP.EQ.1) GO TO 12                  
 11   CONTINUE
 12	CALL UPDATE
C     
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE UPDATE
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C*********************************************************************** 
	DO 10 I=1,L1
         DO 11 J=1,M1
            DO 12 N=1,NFMAX
			 FOLDP(I,J,N)=FOLD(I,J,N)
               FOLD(I,J,N)=F(I,J,N)
			 RHOLD(I,J,N)=RHO(I,J,N)
 12         CONTINUE
 11      CONTINUE
 10   CONTINUE
C     
	ITER=0	!resetting iteration to zero before moving to next time step computation
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE SETUP
C******************************************************************
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C
      DIMENSION UHAT(NI,NJ),VHAT(NI,NJ)
C******************************************************************
    1 FORMAT(//15X,'COMPUTATION  IN  CARTESIAN  COORDINATES')
    2 FORMAT(//15X,'COMPUTATION FOR AXISYMMETRIC SITUATION')
    3 FORMAT(//15X,'COMPUTATION   IN   POLAR   COORDINATES')
    4 FORMAT(14X,40(1H*),//)
C-------------------------------------------------------------------  
      ENTRY DEFLT   
C
      PI=4.0*ATAN(1.0)
C
	IU1=6
	IU2=7
	IMP=1
C
      XL=1.0
      YL=1.0
      NCVLX=5
      NCVLY=5
      POWERX=1.0
      POWERY=1.0
C
      DO 1101 N=1,NZMAX
         POWRX(N)=1.0
         POWRY(N)=1.0
         XZONE(N)=1.0
         YZONE(N)=1.0
         NCVX(N)=5
         NCVY(N)=5
 1101 CONTINUE        
C           
      SMALL=1.E-17
      BIG=1.E17
      MODE=1
      LAST=10
	KP=1
	KTW=0
	KDPL=0
      TIME=0.0       
      DT=BIG   
      RHOCON=1.0
C
      KSTOP=0
      DO 1100 N=1,NFMAX
		KSOLVE(N)=0
		RELAX(N)=1.0
 1100 CONTINUE
C
      DO 1102 I=1,NI
		DO 1103 J=1,NJ
			DO 1104 N=1,NFMAX
				F(I,J,N)=0.0
				FOLD(I,J,N)=0.0
				FOLDP(I,J,N)=0.0
 1104			CONTINUE
 1103		CONTINUE
 1102 CONTINUE
C
      RETURN
C------------------------------------------------------------------
      ENTRY SETUP1                  
      L2=L1-1
      L3=L2-1
      M2=M1-1
      M3=M2-1
      X(1)=XU(2)
      DO 5 I=2,L2
         X(I)=0.5*(XU(I+1)+XU(I))
 5    CONTINUE     
      X(L1)=XU(L1)
      Y(1)=YV(2)
      DO 10 J=2,M2
         Y(J)=0.5*(YV(J+1)+YV(J))
 10   CONTINUE     
      Y(M1)=YV(M1)
      DO 15 I=2,L1
         XDIF(I)=X(I)-X(I-1)
 15   CONTINUE     
      DO 18 I=2,L2
         XCV(I)=XU(I+1)-XU(I)
 18   CONTINUE     
      DO 35 J=2,M1
         YDIF(J)=Y(J)-Y(J-1)
 35   CONTINUE     
      DO 40 J=2,M2
         YCV(J)=YV(J+1)-YV(J)   
 40   CONTINUE     
      IF(MODE.EQ.1) THEN
         DO 52 J=1,M1
            RMN(J)=1.0
            R(J)=1.0
 52      CONTINUE     
      ELSE
         DO 50 J=2,M1
            R(J)=R(J-1)+YDIF(J)	!for polar/axisymmetric problems (MODE=2: AXISYMMETRIC, MODE=3: POLAR)
 50      CONTINUE     
         RMN(2)=R(1)				!FACE POSITION OF POLAR/AXISYMMETRIC COORDINATE CV ALONG r-Direction
         DO 60 J=3,M2
            RMN(J)=RMN(J-1)+YCV(J-1)
 60      CONTINUE     
         RMN(M1)=R(M1)
      ENDIF
      DO 57 J=1,M1
         SX(J)=1.
         SXMN(J)=1.
         IF(MODE.EQ.3) THEN
            SX(J)=R(J)
            IF(J.NE.1) SXMN(J)=RMN(J)
         ENDIF
 57   CONTINUE
      DO 62 J=2,M2
         YCVR(J)=R(J)*YCV(J)	!R_P*DELTA_R_P IN AXISYMMETRIC AND POLAR SYSTEM
         ARX(J)=YCVR(J)	!NORMAL FACE AREA ALONG X-DIRECTION
         IF(MODE.EQ.3) THEN
            ARX(J)=YCV(J)	!NORMAL FACE AREA ALONG THETA-DIRECTION IN POLAR COORDINATES
         ENDIF
 62   CONTINUE            
C
CON,RHO ARRAYS ARE INITIALIZED HERE
C
      DO 95 J=1,M1
		DO 96 I=1,L1
			SC(I,J)=0.
			AP(I,J)=0.
			DO 97 N=1,NFMAX
				RHO(I,J,N)=RHOCON
				RHOLD(I,J,N)=RHOCON
 97			CONTINUE
 96		CONTINUE
 95   CONTINUE
      IF(MODE.EQ.1) PRINT 1
      IF(MODE.EQ.2) PRINT 2
      IF(MODE.EQ.3) PRINT 3
      PRINT 4
C
      RETURN
C---------------------------------------------------------------
      ENTRY SETUP2
COEFFICIENTS OF FINITE VOLUME DISCRETE EQUATIONS-------------------
      IST=2
      JST=2             
      DO 600 N=1,NFMAX
      NF=N
C	   
      CALL RESET
C
      IF(KSOLVE(NF).EQ.0) GO TO 600
C
	CALL DENSE
C
      CALL GAMSOR
C
      REL=1.-RELAX(NF)
      DO 602 I=2,L2
      AREA=R(1)*XCV(I)
      DIFF=AREA*GAM(I,1)/YDIF(2)	!COEFFICIENT AT THE SOUTH FACE OF BOTTOM BOUNDARY ADJACENT CV
  602 AJM(I,2)=DIFF		!COEFFICIENT AS(I,2) WHICH IS FALLING AT THE BOTTOM BOUNDARY
      DO 603 J=2,M2
      DIFF=ARX(J)*GAM(1,J)/(XDIF(2)*SX(J))	!COEFFICIENT AT THE WEST FACE OF LEFT BOUNDARY ADJACENT CV
      AIM(2,J)=DIFF	!COEFFICIENT AW(2,J)WHICH IS FALLING AT THE LEFT BOUNDARY
      DO 603 I=2,L2
      IF(I.EQ.L2) GO TO 604
      DIFF=ARX(J)*2.*GAM(I,J)*GAM(I+1,J)/((XCV(I)*GAM(I+1,J)+			!COEFFICIENT AT THE FACES OF CV ALONG X-DIRECTION
     1 XCV(I+1)*GAM(I,J)+SMALL)*SX(J))
      GO TO 605
  604 DIFF=ARX(J)*GAM(L1,J)/(XDIF(L1)*SX(J))	!COEFFICIENT AT THE EAST FACE OF RIGHT BOUNDARY ADJACENT CV
  605 AIM(I+1,J)=DIFF
      AIP(I,J)=AIM(I+1,J)
      AREA=RMN(J+1)*XCV(I)
      IF(J.EQ.M2) GO TO 606
      DIFF=AREA*2.*GAM(I,J)*GAM(I,J+1)/(YCV(J)*GAM(I,J+1)+
     1 YCV(J+1)*GAM(I,J)+SMALL)
      GO TO 607
  606 DIFF=AREA*GAM(I,M1)/YDIF(M1)
  607 AJM(I,J+1)=DIFF
      AJP(I,J)=AJM(I,J+1)
      VOL=YCVR(J)*XCV(I)
      APT=RHOLD(I,J,NF)/DT
	APO=RHO(I,J,NF)/DT
      SC(I,J)=SC(I,J)+APT*FOLD(I,J,NF)
      IF(IMP.EQ.1)THEN
		AP(I,J)=AP(I,J)-APO
		AP(I,J)=(-AP(I,J)*VOL+AIP(I,J)+AIM(I,J)+AJP(I,J)+
	1			AJM(I,J))/RELAX(NF)
		SC(I,J)=SC(I,J)*VOL+REL*AP(I,J)*F(I,J,NF)
	ENDIF
	IF(IMP.EQ.0)THEN
		ANB_SUM=AIP(I,J)+AIM(I,J)+AJP(I,J)+AJM(I,J)
		AP(I,J)=APO*VOL
		SC(I,J)=SC(I,J)*VOL+(APT*VOL-ANB_SUM)*FOLD(I,J,NF)
	ENDIF
  603 CONTINUE 
C
      CALL LC
C
      IF(IMP.EQ.1)CALL TDMA
	IF(IMP.EQ.0)CALL EXPLICIT
C
	CALL RESET
C
  600 CONTINUE
C      
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE SOLVE
C******************************************************************
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C******************************************************************
	ENTRY TDMA
C
COME HERE TO CALCULATE F(I) AT EACH GRID POINT BY TDMA ALGORITHM
C
	LL2=2*L2
	LL=LL2-2
	MM2=2*M2
	MM=MM2-2
	N=NF
C
COME HERE TO DO I-DIRECTION TDMA
C
	DO 60 JJ=2,MM
		J=MIN(JJ,MM2-JJ)
		PT(1)=0.0
		QT(1)=F(1,J,N)
		DO 61 I=2,L2
			A=AP(I,J)
			B=AIP(I,J)
			C=AIM(I,J)
			SC_I=AJP(I,J)*F(I,J+1,N)+AJM(I,J)*F(I,J-1,N)
			D=SC(I,J)+SC_I
			DENO=A-C*PT(I-1)
			TNUM=D+C*QT(I-1)
			PT(I)=B/DENO
			QT(I)=TNUM/DENO
 61		CONTINUE
C
COME HERE TO CALCULATE F AT EACH GRID BY BACK-SUBSTITUTION
C
		DO 62 I=L2,2,-1
			F(I,J,N)=PT(I)*F(I+1,J,N)+QT(I)
 62		CONTINUE
 60	CONTINUE
C
COME HERE TO DO J-DIRECTION TDMA
C
	DO 63 II=2,LL
		I=MIN(II,LL2-II)
		PT(1)=0.0
		QT(1)=F(I,1,N)
		DO 64 J=2,M2
			A=AP(I,J)
			B=AJP(I,J)
			C=AJM(I,J)
			SC_J=AIP(I,J)*F(I+1,J,N)+AIM(I,J)*F(I-1,J,N)
			D=SC(I,J)+SC_J
			DENO=A-C*PT(J-1)
			TNUM=D+C*QT(J-1)
			PT(J)=B/DENO
			QT(J)=TNUM/DENO
 64		CONTINUE
C
COME HERE TO CALCULATE F AT EACH GRID BY BACK-SUBSTITUTION
C
		DO 65 J=M2,2,-1
			F(I,J,N)=PT(J)*F(I,J+1,N)+QT(J)
 65		CONTINUE
 63	CONTINUE
C
	RETURN
C-----------------------------------------------------------------
	ENTRY EXPLICIT
C
	N=NF
	DO 70 I=2,L2
	DO 70 J=2,M2
			SUM=AIP(I,J)*FOLD(I+1,J,N)+AIM(I,J)*FOLD(I-1,J,N)+
	1			AJP(I,J)*FOLD(I,J+1,N)+AJM(I,J)*FOLD(I,J-1,N)
			TNUM=SC(I,J)+SUM
     			F(I,J,N)=TNUM/AP(I,J)
 70	CONTINUE							
C
	RETURN
C------------------------------------------------------------------
      ENTRY RESET
C
      DO 400 J=2,M2
      DO 400 I=2,L2
      SC(I,J)=0.
      AP(I,J)=0.
  400 CONTINUE
C-----------------------------------------------------------------
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE SUPPLY
C******************************************************************
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C******************************************************************
      ENTRY GFACE		!GENERATING FACES OF CVs
C
CONSTRUCT THE X-DIRECTION FACES
      L1=NCVLX+2
      XU(2)=0.
      XU(L1)=XL
      L2=L1-1
      FCVLX=FLOAT(NCVLX)
      DO 21 I=3,L2
      DD=FLOAT(I-2)/FCVLX
      IF(POWERX.GT.0.) THEN
      XU(I)=XL*DD**POWERX
      ELSE
      XU(I)=XL*(1.-(1.-DD)**(-POWERX))
      ENDIF
 21   CONTINUE
CONSTRUCT THE Y-DIRECTION FACES
      M1=NCVLY+2
      YV(2)=0.
      YV(M1)=YL
      M2=M1-1
      FCVLY=FLOAT(NCVLY)
      DO 31 J=3,M2
      DD=FLOAT(J-2)/FCVLY
      IF(POWERY.GT.0.) THEN
      YV(J)=YL*DD**POWERY
      ELSE
      YV(J)=YL*(1.-(1.-DD)**(-POWERY))
      ENDIF
 31   CONTINUE  
C  
      RETURN
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
      ENTRY GZFACE
CONSTRUCT THE FACES ZONE-BY-ZONE
C
CONSIDER THE X DIRECTION
      XU(2)=0.
      I2=2
      DO 1000 NZ=1,NZX
      FCVLX=FLOAT(NCVX(NZ))
      ILAST=I2
      I1=ILAST+1
      I2=ILAST+NCVX(NZ)
      DO 1000 I=I1,I2
      DD=FLOAT(I-ILAST)/FCVLX
      IF(POWRX(NZ).GT.0.) THEN
      XU(I)=XU(ILAST)+XZONE(NZ)*DD**POWRX(NZ)
      ELSE
      XU(I)=XU(ILAST)+XZONE(NZ)*(1.-(1.-DD)**(-POWRX(NZ)))
      ENDIF
 1000 CONTINUE
      L1=I2
C
CONSIDER THE Y DIRECTION
      YV(2)=0.
      J2=2
      DO 1100 NZ=1,NZY
      FCVLY=FLOAT(NCVY(NZ))
      JLAST=J2
      J1=JLAST+1
      J2=JLAST+NCVY(NZ)
      DO 1100 J=J1,J2
      DD=FLOAT(J-JLAST)/FCVLY
      IF(POWRY(NZ).GT.0.) THEN
      YV(J)=YV(JLAST)+YZONE(NZ)*DD**POWRY(NZ)
      ELSE
      YV(J)=YV(JLAST)+YZONE(NZ)*(1.-(1.-DD)**(-POWRY(NZ)))
      ENDIF
 1100 CONTINUE
      M1=J2
C
      RETURN  
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC