CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      PROGRAM MAIN
C***********************************************************************
	INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C***********************************************************************
C	CALL GETIME(1,ITIMET)
      CALL DEFLT
      CALL GRID
      CALL SETUP1
      CALL BEGIN 
	CALL DENSE
      CALL UPDATE
      DO 10 ISTEP=1,NSTPS
         CALL GTIME
         TIME=TIME+DT
         CALL TIMITR
         CALL BOUND
         CALL OUPT1
 10   CONTINUE
C	CALL GETIME(2,ITIMET)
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
      DO 10 ITER=1,NREPT
		CALL BOUND
		CALL SETUP2  
		CALL OUTPUT
		IF(KSTOP.EQ.1)GOTO 11
 10	CONTINUE                    
 11	CONTINUE
C
      CALL UPDATE
C     
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE UPDATE
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C***********************************************************************
C     
      DO 10 I=1,L1
         DO 11 J=1,M1
            DO 12 N=1,NFMAX
              FOLD(I,J,N)=F(I,J,N)
			RHOLD(I,J,N)=RHO(I,J,N)
 12         CONTINUE
 11      CONTINUE
 10   CONTINUE
C     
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
	PRINTF='print.dat'
      NP=4
C
      PI=4.0*ATAN(1.0)
C
	IU1=6
	IU2=7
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
	KSCHEME=4
      LAST=10
      TIME=0.0       
      DT=BIG   
      IPREF=1
      JPREF=1
      RHOCON=1.0
C
      KSTOP=0
      DO 1100 N=1,NFMAX
         KSOLVE(N)=0
         KPRINT(N)=0
         KBLK(N)=0      
         RELAX(N)=1.0
         NTIMES(N)=10
 1100 CONTINUE
C
      DO 1102 I=1,NI
         DO 1103 J=1,NJ
            DO 1104 N=1,NFMAX
               F(I,J,N)=0.0
               FOLD(I,J,N)=0.0
 1104       CONTINUE
 1103    CONTINUE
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
      DO 20 I=3,L2
         XCVS(I)=XDIF(I)
 20   CONTINUE     
      XCVS(3)=XCVS(3)+XDIF(2)
      XCVS(L2)=XCVS(L2)+XDIF(L1)
      DO 22 I=3,L3
         XCVI(I)=0.5*XCV(I)
         XCVIP(I)=XCVI(I)
 22   CONTINUE     
      XCVIP(2)=XCV(2)
      XCVI(L2)=XCV(L2)
      DO 35 J=2,M1
         YDIF(J)=Y(J)-Y(J-1)
 35   CONTINUE     
      DO 40 J=2,M2
         YCV(J)=YV(J+1)-YV(J)   
 40   CONTINUE     
      DO 45 J=3,M2
         YCVS(J)=YDIF(J)
 45   CONTINUE     
      YCVS(3)=YCVS(3)+YDIF(2)
      YCVS(M2)=YCVS(M2)+YDIF(M1)
      IF(MODE.EQ.1) THEN
         DO 52 J=1,M1
            RMN(J)=1.0
            R(J)=1.0
 52      CONTINUE     
      ELSE
         DO 50 J=2,M1
            R(J)=R(J-1)+YDIF(J)
 50      CONTINUE     
         RMN(2)=R(1)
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
         YCVR(J)=R(J)*YCV(J)
         ARX(J)=YCVR(J)
         IF(MODE.EQ.3) THEN
            ARX(J)=YCV(J)
         ENDIF
 62   CONTINUE
      DO 64 J=4,M3
         YCVRS(J)=0.5*(R(J)+R(J-1))*YDIF(J)
 64   CONTINUE     
      YCVRS(3)=0.5*(R(3)+R(1))*YCVS(3)
      YCVRS(M2)=0.5*(R(M1)+R(M3))*YCVS(M2)
      IF(MODE.EQ.2) THEN
         DO 65 J=3,M3
            ARXJ(J)=0.25*(1.+RMN(J)/R(J))*ARX(J)
            ARXJP(J)=ARX(J)-ARXJ(J)
 65      CONTINUE     
      ELSE
         DO 66 J=3,M3
            ARXJ(J)=0.5*ARX(J)
            ARXJP(J)=ARXJ(J)
 66      CONTINUE
      ENDIF                     
      ARXJP(2)=ARX(2)
      ARXJ(M2)=ARX(M2)
      DO 70 J=3,M3     
         FV(J)=ARXJP(J)/ARX(J)
         FVP(J)=1.-FV(J)
 70   CONTINUE                  
      DO 85 I=3,L2
         FX(I)=0.5*XCV(I-1)/XDIF(I)
         FXM(I)=1.-FX(I)
 85   CONTINUE      
      FX(2)=0.
      FXM(2)=1.
      FX(L1)=1.
      FXM(L1)=0.
      DO 90 J=3,M2
         FY(J)=0.5*YCV(J-1)/YDIF(J)
         FYM(J)=1.-FY(J)
 90   CONTINUE     
      FY(2)=0.
      FYM(2)=1.
      FY(M1)=1.
      FYM(M1)=0.
CON,AP,U,V,RHO,PC AND P ARRAYS ARE INITIALIZED HERE
      DO 95 J=1,M1
         DO 96 I=1,L1
            PC(I,J)=0.
            U(I,J)=0.
            V(I,J)=0.
            SC(I,J)=0.
            AP(I,J)=0.
            P(I,J)=0.
		DO 97 N=1,NFMAX
			RHO(I,J,N)=RHOCON
			RHOLD(I,J,N)=RHOCON
 97		CONTINUE
 96      CONTINUE
 95   CONTINUE
      IF(MODE.EQ.1)PRINT 1
      IF(MODE.EQ.2)PRINT 2
      IF(MODE.EQ.3)PRINT 3
      PRINT 4
C
      RETURN
C---------------------------------------------------------------
      ENTRY SETUP2
C
COME HERE TO COMPUTE COEFFICIENTS OF DISCRETE U EQUATION
C
      NF=1
      IF(KSOLVE(NF).EQ.0) GO TO 500
      IST=3
      JST=2
C
	CALL DENSE
      CALL GAMSOR
C
      REL=1.-RELAX(NF)
      DO 102 I=3,L2
      FL=XCVI(I)*V(I,2)*RHO(I,1,NF)
      FLM=XCVIP(I-1)*V(I-1,2)*RHO(I-1,1,NF)
      FLOW=R(1)*(FL+FLM)
      DIFF=R(1)*(XCVI(I)*GAM(I,1)+XCVIP(I-1)*GAM(I-1,1))/YDIF(2)
      CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
  102 AJM(I,2)=ACOF+DMAX1(0.0D0,FLOW)
      DO 103 J=2,M2
      FLOW=ARX(J)*U(2,J)*RHO(1,J,NF)
      DIFF=ARX(J)*GAM(1,J)/(XCV(2)*SX(J))
      CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AIM(3,J)=ACOF+DMAX1(0.0D0,FLOW)
      DO 103 I=3,L2
      IF(I.EQ.L2) GO TO 104
      FL=U(I,J)*(FX(I)*RHO(I,J,NF)+FXM(I)*RHO(I-1,J,NF))
      FLP=U(I+1,J)*(FX(I+1)*RHO(I+1,J,NF)+FXM(I+1)*RHO(I,J,NF))
      FLOW=ARX(J)*0.5*(FL+FLP)
      DIFF=ARX(J)*GAM(I,J)/(XCV(I)*SX(J))
      GO TO 105
  104 FLOW=ARX(J)*U(L1,J)*RHO(L1,J,NF)
      DIFF=ARX(J)*GAM(L1,J)/(XCV(L2)*SX(J))
  105 CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AIM(I+1,J)=ACOF+DMAX1(0.0D0,FLOW)
      AIP(I,J)=AIM(I+1,J)-FLOW
      IF(J.EQ.M2) GO TO 106
      FL=XCVI(I)*V(I,J+1)*(FY(J+1)*RHO(I,J+1,NF)+FYM(J+1)*RHO(I,J,NF))
      FLM=XCVIP(I-1)*V(I-1,J+1)*(FY(J+1)*RHO(I-1,J+1,NF)+FYM(J+1)*
     1 RHO(I-1,J,NF))
      GM=GAM(I,J)*GAM(I,J+1)/(YCV(J)*GAM(I,J+1)+YCV(J+1)*GAM(I,J)+
     1 SMALL)*XCVI(I)
      GMM=GAM(I-1,J)*GAM(I-1,J+1)/(YCV(J)*GAM(I-1,J+1)+YCV(J+1)*
     1 GAM(I-1,J)+SMALL)*XCVIP(I-1)
      DIFF=RMN(J+1)*2.*(GM+GMM)
      GO TO 107
  106 FL=XCVI(I)*V(I,M1)*RHO(I,M1,NF)
      FLM=XCVIP(I-1)*V(I-1,M1)*RHO(I-1,M1,NF)
      DIFF=R(M1)*(XCVI(I)*GAM(I,M1)+XCVIP(I-1)*GAM(I-1,M1))/YDIF(M1)
  107 FLOW=RMN(J+1)*(FL+FLM)
      CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AJM(I,J+1)=ACOF+DMAX1(0.0D0,FLOW)
      AJP(I,J)=AJM(I,J+1)-FLOW
      VOL=YCVR(J)*XCVS(I)
      APT=(RHOLD(I,J,NF)*XCVI(I)+RHOLD(I-1,J,NF)*XCVIP(I-1))
     1/(XCVS(I)*DT)
      AP(I,J)=AP(I,J)-APT
      SC(I,J)=SC(I,J)+APT*UOLD(I,J)
      AP(I,J)=(-AP(I,J)*VOL+AIP(I,J)+AIM(I,J)+AJP(I,J)+AJM(I,J))
     1/RELAX(NF)
      SC(I,J)=SC(I,J)*VOL+REL*AP(I,J)*U(I,J)
      DU(I,J)=VOL/(XDIF(I)*SX(J))
      DU(I,J)=DU(I,J)/AP(I,J)
  103 CONTINUE
      DO 130 K=1,6
      DO 130 J=JST,M2
      DO 130 I=IST,L2
      COFU(I,J,K)=COF(I,J,K)	!TO STORE Sc,AE,AW,AN,AS,AP SEQUENTIALLY FOR DISCRETE U-MOMENTUM EQUATION
  130 CONTINUE
C
COME HERE TO COMPUTE COEFFICIENTS OF  DISCRETE V  EQUATION
C
      NF=2
C
      CALL RESET	!TO SET AP(I,J) AND Sc (DEFINED AS CON(I,J)) TO ZERO BEFORE COMPUTING IT AFRESH
C
      IST=2
      JST=3
C
	CALL DENSE
      CALL GAMSOR
C
      REL=1.-RELAX(NF)
      DO 202 I=2,L2
      AREA=R(1)*XCV(I)
      FLOW=AREA*V(I,2)*RHO(I,1,NF)
      DIFF=AREA*GAM(I,1)/YCV(2)
      CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
  202 AJM(I,3)=ACOF+DMAX1(0.0D0,FLOW)
      DO 203 J=3,M2
      FL=ARXJ(J)*U(2,J)*RHO(1,J,NF)
      FLM=ARXJP(J-1)*U(2,J-1)*RHO(1,J-1,NF)
      FLOW=FL+FLM
      DIFF=(ARXJ(J)*GAM(1,J)+ARXJP(J-1)*GAM(1,J-1))/(XDIF(2)*SXMN(J))
      CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AIM(2,J)=ACOF+DMAX1(0.0D0,FLOW)
      DO 203 I=2,L2
      IF(I.EQ.L2) GO TO 204
      FL=ARXJ(J)*U(I+1,J)*(FX(I+1)*RHO(I+1,J,NF)+FXM(I+1)*RHO(I,J,NF))
      FLM=ARXJP(J-1)*U(I+1,J-1)*(FX(I+1)*RHO(I+1,J-1,NF)+FXM(I+1)*
     1 RHO(I,J-1,NF))
      GM=GAM(I,J)*GAM(I+1,J)/(XCV(I)*GAM(I+1,J)+XCV(I+1)*GAM(I,J)+
     1 SMALL)*ARXJ(J)
      GMM=GAM(I,J-1)*GAM(I+1,J-1)/(XCV(I)*GAM(I+1,J-1)+XCV(I+1)*
     1 GAM(I,J-1)+SMALL)*ARXJP(J-1)
      DIFF=2.*(GM+GMM)/SXMN(J)
      GO TO 205
  204 FL=ARXJ(J)*U(L1,J)*RHO(L1,J,NF)
      FLM=ARXJP(J-1)*U(L1,J-1)*RHO(L1,J-1,NF)
      DIFF=(ARXJ(J)*GAM(L1,J)+ARXJP(J-1)*GAM(L1,J-1))/(XDIF(L1)*SXMN(J))
  205 FLOW=FL+FLM
      CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AIM(I+1,J)=ACOF+DMAX1(0.0D0,FLOW)
      AIP(I,J)=AIM(I+1,J)-FLOW
      IF(J.EQ.M2) GO TO 206
      AREA=R(J)*XCV(I)
      FL=V(I,J)*(FY(J)*RHO(I,J,NF)+FYM(J)*RHO(I,J-1,NF))*RMN(J)
      FLP=V(I,J+1)*(FY(J+1)*RHO(I,J+1,NF)+FYM(J+1)*RHO(I,J,NF))*RMN(J+1)
      FLOW=(FV(J)*FL+FVP(J)*FLP)*XCV(I)
      DIFF=AREA*GAM(I,J)/YCV(J)
      GO TO 207
  206 AREA=R(M1)*XCV(I)
      FLOW=AREA*V(I,M1)*RHO(I,M1,NF)
      DIFF=AREA*GAM(I,M1)/YCV(M2)
  207 CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AJM(I,J+1)=ACOF+DMAX1(0.0D0,FLOW)
      AJP(I,J)=AJM(I,J+1)-FLOW
      VOL=YCVRS(J)*XCV(I)
      SXT=SX(J)
      IF(J.EQ.M2) SXT=SX(M1)
      SXB=SX(J-1)
      IF(J.EQ.3) SXB=SX(1)
      APT=(ARXJ(J)*RHOLD(I,J,NF)*0.5*(SXT+SXMN(J))
     1+ARXJP(J-1)*RHOLD(I,J-1,NF)
     1*0.5*(SXB+SXMN(J)))/(YCVRS(J)*DT)
      AP(I,J)=AP(I,J)-APT
      SC(I,J)=SC(I,J)+APT*VOLD(I,J)
      AP(I,J)=(-AP(I,J)*VOL+AIP(I,J)+AIM(I,J)+AJP(I,J)+AJM(I,J))
     1/RELAX(NF)
      SC(I,J)=SC(I,J)*VOL+REL*AP(I,J)*V(I,J)
      DV(I,J)=VOL/YDIF(J)
      DV(I,J)=DV(I,J)/AP(I,J)
  203 CONTINUE
      DO 230 K=1,6
      DO 230 J=JST,M2
      DO 230 I=IST,L2
  230 COFV(I,J,K)=COF(I,J,K)	!TO STORE Sc,AE,AW,AN,AS,AP SEQUENTIALLY FOR DISCRETE V-MOMENTUM EQUATION
C
CALCULATE UHAT AND VHAT AS PER SIMPLER ALGORITHM
C
      DO 150 J=2,M2
      DO 150 I=3,L2
  150 UHAT(I,J)=(COFU(I,J,2)*U(I+1,J)+COFU(I,J,3)*U(I-1,J)+COFU(I,J,4)
     1 *U(I,J+1)+COFU(I,J,5)*U(I,J-1)+COFU(I,J,1))/COFU(I,J,6)
      DO 250 J=3,M2
      DO 250 I=2,L2
  250 VHAT(I,J)=(COFV(I,J,2)*V(I+1,J)+COFV(I,J,3)*V(I-1,J)+COFV(I,J,4)
     1 *V(I,J+1)+COFV(I,J,5)*V(I,J-1)+COFV(I,J,1))/COFV(I,J,6)
C
COME HERE TO COMPUTE COEFFICIENTS OF PRESSURE EQUATION
C
      NF=3
C
      CALL RESET	!TO SET AP(I,J) AND Sc (DEFINED AS CON(I,J)) TO ZERO BEFORE COMPUTING IT AFRESH
C
      IST=2
      JST=2
C
	CALL DENSE
      CALL GAMSOR
C
      DO 410 J=2,M2
      DO 410 I=2,L2
         VOL=YCVR(J)*XCV(I)
         SC(I,J)=SC(I,J)+(RHOLD(I,J,NF)-RHO(I,J,NF))/DT
  410 SC(I,J)=SC(I,J)*VOL
      DO 402 I=2,L2
      ARHO=R(1)*XCV(I)*RHO(I,1,NF)
      SC(I,2)=SC(I,2)+ARHO*V(I,2)
  402 AJM(I,2)=0.
      DO 403 J=2,M2
      ARHO=ARX(J)*RHO(1,J,NF)
      SC(2,J)=SC(2,J)+ARHO*U(2,J)
      AIM(2,J)=0.
      DO 403 I=2,L2
      IF(I.EQ.L2) GO TO 404
      ARHO=ARX(J)*(FX(I+1)*RHO(I+1,J,NF)+FXM(I+1)*RHO(I,J,NF))
      FLOW=ARHO*UHAT(I+1,J)
      SC(I,J)=SC(I,J)-FLOW
      SC(I+1,J)=SC(I+1,J)+FLOW
      AIP(I,J)=ARHO*DU(I+1,J)
      AIM(I+1,J)=AIP(I,J)
      GO TO 405
  404 ARHO=ARX(J)*RHO(L1,J,NF)
      SC(I,J)=SC(I,J)-ARHO*U(L1,J)
      AIP(I,J)=0.
  405 IF(J.EQ.M2) GO TO 406
      ARHO=RMN(J+1)*XCV(I)*(FY(J+1)*RHO(I,J+1,NF)+FYM(J+1)*RHO(I,J,NF))
      FLOW=ARHO*VHAT(I,J+1)
      SC(I,J)=SC(I,J)-FLOW
      SC(I,J+1)=SC(I,J+1)+FLOW
      AJP(I,J)=ARHO*DV(I,J+1)
      AJM(I,J+1)=AJP(I,J)
      GO TO 407
  406 ARHO=RMN(M1)*XCV(I)*RHO(I,M1,NF)
      SC(I,J)=SC(I,J)-ARHO*V(I,M1)
      AJP(I,J)=0.
  407 AP(I,J)=AIP(I,J)+AIM(I,J)+AJP(I,J)+AJM(I,J)
  403 CONTINUE
      DO 421 J=2,M2
      DO 421 I=2,L2
      AP(I,J)=AP(I,J)/RELAX(NP)
  421 SC(I,J)=SC(I,J)+(1.0-RELAX(NP))*AP(I,J)*P(I,J)
      DO 350 K=2,5
      DO 350 J=JST,M2
      DO 350 I=IST,L2
  350 COFP(I,J,K)=COF(I,J,K)	!STORE COEFFICIENTS (Sc,AE,AW,AN,AS,AP) OF PRESSURE EQUATION
      NF=NP
C
      CALL SOLVE  !TO GET PRESSURE ACCORDING TO THE GUESSED VELOCITY FIELD (PART OF SIMPLER ALGORITHM)
C
COMPUTE U AND V USING THE GUESS PRESSURE (WHICH IS COMPUTED PRESSURE OF SIMPLER) - AS PER SIMPLE ALGORITHM
C
      NF=1
      IST=3
      JST=2
      DO 550 K=1,6
      DO 550 J=JST,M2
      DO 550 I=IST,L2
  550 COF(I,J,K)=COFU(I,J,K)
      DO 551 J=JST,M2
      DO 551 I=IST,L2
  551 SC(I,J)=SC(I,J)+DU(I,J)*AP(I,J)*(P(I-1,J)-P(I,J))	!CON(I,J) IS THE SOURCE SUPPLIED BY THE USER FOR U-MOMENTUM
C
      CALL SOLVE	!TO GET U
C
      NF=2
      IST=2
      JST=3
      DO 552 K=1,6
      DO 552 J=JST,M2
      DO 552 I=IST,L2
  552 COF(I,J,K)=COFV(I,J,K)
      DO 553 J=JST,M2
      DO 553 I=IST,L2
  553 SC(I,J)=SC(I,J)+DV(I,J)*AP(I,J)*(P(I,J-1)-P(I,J))	!CON(I,J) IS THE SOURCE SUPPLIED BY THE USER FOR V-MOMENTUM
C
      CALL SOLVE	!TO GET V
C
COME HERE TO COMPUTE COEFFICIENTS OF PRESSURE CORRECTION EQUATION
C
      NF=3
C
      CALL RESET	!TO SET AP(I,J) AND Sc (DEFINED AS CON(I,J)) TO ZERO BEFORE COMPUTING IT AFRESH
C
      IST=2
      JST=2
      DO 554 K=2,5
      DO 554 J=JST,M2
      DO 554 I=IST,L2
  554 COF(I,J,K)=COFP(I,J,K)	!TRANSFERS COEFFICIENTS OF PRESSURE EQUATION HERE (AS IT IS SAME FOR PRESSURE CORRECTION EQUATION TOO EXCEPT THE SOURCE TERM)
C
	CALL DENSE
      CALL GAMSOR
C
      SMAX=0.
      SSUM=0.
      DO 510 J=2,M2
      DO 510 I=2,L2
         VOL=YCVR(J)*XCV(I)
         SC(I,J)=SC(I,J)+(RHOLD(I,J,NF)-RHO(I,J,NF))/DT
  510 SC(I,J)=SC(I,J)*VOL
      DO 502 I=2,L2
      ARHO=R(1)*XCV(I)*RHO(I,1,NF)
      SC(I,2)=SC(I,2)+ARHO*V(I,2)
  502 CONTINUE
      DO 503 J=2,M2
      ARHO=ARX(J)*RHO(1,J,NF)
      SC(2,J)=SC(2,J)+ARHO*U(2,J)
      DO 503 I=2,L2
      IF(I.EQ.L2) GO TO 504
      ARHO=ARX(J)*(FX(I+1)*RHO(I+1,J,NF)+FXM(I+1)*RHO(I,J,NF))
      FLOW=ARHO*U(I+1,J)
      SC(I,J)=SC(I,J)-FLOW
      SC(I+1,J)=SC(I+1,J)+FLOW
      GO TO 505
  504 ARHO=ARX(J)*RHO(L1,J,NF)
      SC(I,J)=SC(I,J)-ARHO*U(L1,J)
  505 IF(J.EQ.M2) GO TO 506
      ARHO=RMN(J+1)*XCV(I)*(FY(J+1)*RHO(I,J+1,NF)+FYM(J+1)*RHO(I,J,NF))
      FLOW=ARHO*V(I,J+1)
      SC(I,J)=SC(I,J)-FLOW
      SC(I,J+1)=SC(I,J+1)+FLOW
      GO TO 507
  506 ARHO=RMN(M1)*XCV(I)*RHO(I,M1,NF)
      SC(I,J)=SC(I,J)-ARHO*V(I,M1)
  507 AP(I,J)=AIP(I,J)+AIM(I,J)+AJP(I,J)+AJM(I,J)
      PC(I,J)=0.
      SMAX=DMAX1(SMAX,DABS(SC(I,J)))
      SSUM=SSUM+SC(I,J)
  503 CONTINUE
C
      CALL SOLVE	!TO GET PRESSURE CORRECTION FIELD
C
COME HERE TO CORRECT THE VELOCITIES
C
      DO 521 J=2,M2
      DO 521 I=2,L2
      IF(I.NE.2) U(I,J)=U(I,J)+DU(I,J)*(PC(I-1,J)-PC(I,J))
      IF(J.NE.2) V(I,J)=V(I,J)+DV(I,J)*(PC(I,J-1)-PC(I,J))
  521 CONTINUE
  500 CONTINUE
C-----------------FLOW FIELD COMPUTATION ENDS HERE----------------- 
C  
COME HERE TO COMPUTE COEFFICIENTS OF OTHER EQUATIONS (SUCH AS ENERGY, SPECIES, ETC.)
C
      IST=2
      JST=2             
      DO 600 N=5,NFMAX
      NF=N 
C	  
      CALL RESET	!TO SET AP(I,J) AND Sc (DEFINED AS CON(I,J)) TO ZERO BEFORE COMPUTING IT AFRESH
C
      IF(KSOLVE(NF).EQ.0) GO TO 600	
C
	CALL DENSE
      CALL GAMSOR
C
      REL=1.-RELAX(NF)
      DO 602 I=2,L2
      AREA=R(1)*XCV(I)
      FLOW=AREA*V(I,2)*RHO(I,1,NF)
      DIFF=AREA*GAM(I,1)/YDIF(2)
      CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
  602 AJM(I,2)=ACOF+DMAX1(0.0D0,FLOW)
      DO 603 J=2,M2
      FLOW=ARX(J)*U(2,J)*RHO(1,J,NF)
      DIFF=ARX(J)*GAM(1,J)/(XDIF(2)*SX(J))
      CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AIM(2,J)=ACOF+DMAX1(0.0D0,FLOW)
      DO 603 I=2,L2
      IF(I.EQ.L2) GO TO 604
      FLOW=ARX(J)*U(I+1,J)*(FX(I+1)*RHO(I+1,J,NF)+FXM(I+1)*RHO(I,J,NF))
      DIFF=ARX(J)*2.*GAM(I,J)*GAM(I+1,J)/((XCV(I)*GAM(I+1,J)+
     1 XCV(I+1)*GAM(I,J)+SMALL)*SX(J))
      GO TO 605
  604 FLOW=ARX(J)*U(L1,J)*RHO(L1,J,NF)
      DIFF=ARX(J)*GAM(L1,J)/(XDIF(L1)*SX(J))
  605 CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AIM(I+1,J)=ACOF+DMAX1(0.0D0,FLOW)
      AIP(I,J)=AIM(I+1,J)-FLOW
      AREA=RMN(J+1)*XCV(I)
      IF(J.EQ.M2) GO TO 606
      FLOW=AREA*V(I,J+1)*(FY(J+1)*RHO(I,J+1,NF)+FYM(J+1)*RHO(I,J,NF))
      DIFF=AREA*2.*GAM(I,J)*GAM(I,J+1)/(YCV(J)*GAM(I,J+1)+
     1 YCV(J+1)*GAM(I,J)+SMALL)
      GO TO 607
  606 FLOW=AREA*V(I,M1)*RHO(I,M1,NF)
      DIFF=AREA*GAM(I,M1)/YDIF(M1)
  607 CALL DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
      AJM(I,J+1)=ACOF+DMAX1(0.0D0,FLOW)
      AJP(I,J)=AJM(I,J+1)-FLOW
      VOL=YCVR(J)*XCV(I)
      APT=RHOLD(I,J,NF)/DT
      AP(I,J)=AP(I,J)-APT
      SC(I,J)=SC(I,J)+APT*FOLD(I,J,NF)
      AP(I,J)=(-AP(I,J)*VOL+AIP(I,J)+AIM(I,J)+AJP(I,J)+AJM(I,J))
     1/RELAX(NF)
      SC(I,J)=SC(I,J)*VOL+REL*AP(I,J)*F(I,J,NF)
  603 CONTINUE 
C
      CALL LC
      CALL SOLVE
C
  600 CONTINUE
C      
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE DIFLOW(KSCHEME,FLOW,DIFF,ACOF)
C********************************************************************
      DOUBLE PRECISION FLOW,DIFF,ACOF,TEMP
C******************************************************************
      ACOF=DIFF
      IF(FLOW.EQ.0.D0) RETURN
C	
COME HERE TO APPLY DIFFERENT CONV-DIFF SCHEMES FROM PATANKAR (HERE IT IS COMPUTING A(MOD(Pe)) FUNCTION)
C
	IF(KSCHEME.EQ.1)THEN			!CD SCHEME: KSCHEME=1
		ACOF=DIFF-DABS(FLOW)*0.5D0
	ENDIF
C
	IF(KSCHEME.EQ.2)ACOF=DIFF		!UPWIND SCHEME
C
	IF(KSCHEME.EQ.3)THEN
		ACOF=0.D0
      	TEMP=DIFF-DABS(FLOW)*0.5D0	!HYBRID SCHEME
		IF(TEMP.LE.0.D0)RETURN
		ACOF=TEMP
	ENDIF
C
	IF(KSCHEME.EQ.4)THEN			!POWER LAW SCHEME: KSCHEME=4
      TEMP=DIFF-DABS(FLOW)*0.1D0
      ACOF=0.D0
      IF(TEMP.LE.0.D0)RETURN
      TEMP=TEMP/DIFF
      ACOF=DIFF*TEMP*TEMP*TEMP*TEMP*TEMP
	ENDIF
C
	IF(KSCHEME.EQ.5)THEN
		TEMP=EXP(DABS(FLOW)/DIFF)-1.0	!EXPONENTIAL SCHEME
		ACOF=DABS(FLOW)/TEMP
	ENDIF
C
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE SOLVE	!TDMA ALGORITHM
C******************************************************************
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C******************************************************************
      ISTF=IST-1
      JSTF=JST-1
      IT1=L2+IST
      JT1=M2+JST
C
	LL2=2*L2
	LL=LL2-IST
	MM2=2*M2
	MM=MM2-JST
C******************************************************************
	DO 999 NT=1,NTIMES(NF)
      N=NF
C
COME HERE TO DO I-DIRECTION TDMA
C
      DO 90 JJ=JST,MM
	J=MIN(JJ,MM2-JJ)
      PT(ISTF)=0.
      QT(ISTF)=F(ISTF,J,N)
      DO 70 I=IST,L2
      DENOM=AP(I,J)-PT(I-1)*AIM(I,J)
      PT(I)=AIP(I,J)/DENOM
      TEMP=SC(I,J)+AJP(I,J)*F(I,J+1,N)+AJM(I,J)*F(I,J-1,N)
      QT(I)=(TEMP+AIM(I,J)*QT(I-1))/DENOM
   70 CONTINUE
C
COME HERE TO CALCULATE F AT EACH GRID BY BACK-SUBSTITUTION
C
      DO 80 II=IST,L2
      I=IT1-II
   80 F(I,J,N)=F(I+1,J,N)*PT(I)+QT(I)
C
   90 CONTINUE
C
COME HERE TO DO J-DIRECTION TDMA
C
      DO 290 II=IST,LL
	I=MIN(II,LL2-II)
      PT(JSTF)=0.
      QT(JSTF)=F(I,JSTF,N)
      DO 270 J=JST,M2
      DENOM=AP(I,J)-PT(J-1)*AJM(I,J)
      PT(J)=AJP(I,J)/DENOM
      TEMP=SC(I,J)+AIP(I,J)*F(I+1,J,N)+AIM(I,J)*F(I-1,J,N)
      QT(J)=(TEMP+AJM(I,J)*QT(J-1))/DENOM
  270 CONTINUE
C
COME HERE TO CALCULATE F AT EACH GRID BY BACK-SUBSTITUTION
C
      DO 280 JJ=JST,M2
      J=JT1-JJ
  280 F(I,J,N)=F(I,J+1,N)*PT(J)+QT(J)
C
  290 CONTINUE
C*******************************************
  999	CONTINUE
C-------------------------------------------
      ENTRY RESET
C-------------------------------------------
      DO 400 J=2,M2
      DO 400 I=2,L2
      SC(I,J)=0.
      AP(I,J)=0.
  400 CONTINUE
C
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE SUPPLY
C******************************************************************
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
      ENTRY GFACE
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
      RETURN
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
      ENTRY GZFACE
CONSTRUCT FACES ZONE-BY-ZONE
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
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE TCPLTU
C-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
C-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-
      WRITE(31,*)
     +' VARIABLES = "X","Y","U","V","T","T1"'
C
      WRITE(31,360)L1,M1
       DO 350 J=1,M1
		YY=Y(J)
         DO 351 I=1,L1
			XX=X(I)
			IF(I.EQ.1) THEN
				UU=U(2,J)
			ELSEIF(I.EQ.L1) THEN
				UU=U(L1,J)
			ELSE
				UU=0.5*(U(I+1,J)+U(I,J))
			ENDIF
			IF(J.EQ.1) THEN
				VV=V(I,2)
			ELSEIF(J.EQ.M1) THEN
				VV=V(I,M1)
			ELSE
				VV=0.5*(V(I,J+1)+V(I,J))
			ENDIF
            WRITE(31,353) XX,YY,UU,VV,F(I,J,5),F(I,J,6)
 351     CONTINUE
 350  CONTINUE
C      CLOSE(31)
C
 360  FORMAT(1X,' ZONE T="SS"   I=',I3,' J=',I3,' F=POINT')
 353  FORMAT(1X,12E11.3)
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
