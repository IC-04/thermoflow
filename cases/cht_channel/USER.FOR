C=======================================================================
C  USER MODULE FOR FVM-CD-SOLVER-2D : CONJUGATE HEAT TRANSFER (CHT)
C  HEAT-GENERATING SOLID WALL COOLED BY A LAMINAR CHANNEL FLOW
C  (THERMOFLOW APPLICATION CASE: 2D SLICE OF A COOLING-JACKET WALL)
C
C  NEW FILE (NOT PART OF THE PROFESSOR-PROVIDED SOURCE). WRITTEN FOR
C  THIS PROJECT. THE INHERITED SOLVER IS USED
C  UNCHANGED (PATCH CD-01 IS NEEDED ONLY TO SELECT KSCHEME).
C
C  DIMENSIONAL SI FORM, 2D CARTESIAN (X = FLOW DIRECTION, Y = ACROSS):
C   FLUID: DIV(RHO U) = 0
C          RHO U.GRAD U = -GRAD P + DIV(MU GRAD U)
C          RHO CP (DT/DT + U.GRAD T) = DIV(K GRAD T)
C   SOLID: RHO C DT/DT = DIV(K GRAD T) + QV      (QV ONLY IN SOURCE BLOCK)
C  ONE ENERGY EQUATION (NF=5) SPANS BOTH REGIONS: GAM = K AND
C  RHO(.,.,5) = RHO*CP (THE SOLVER KEEPS A SEPARATE DENSITY PER EQUATION).
C  SOLID-FLUID COUPLING: THE SOLVER'S HARMONIC-MEAN FACE CONDUCTANCE,
C  WHICH IS THE EXACT SERIES RESISTANCE BECAUSE THE INTERFACE IS A
C  CONTROL-VOLUME FACE. NO ITERATION BETWEEN SEPARATE SOLID AND FLUID
C  SOLVERS IS NEEDED; INTERFACE TEMPERATURE FOLLOWS FROM FLUX CONTINUITY.
C  SOLID REGION IS BLOCKED OFF (PATANKAR 1980): EVERY U OR V NODE THAT
C  TOUCHES A SOLID CELL GETS SP = -1E30 (VELOCITY = 0), AND THE SOLID
C  CARRIES MU = 1E10*MU_F SO THE HARMONIC MEAN RETURNS THE CORRECT WALL
C  SHEAR (MU/(DY/2)) IN THE FIRST FLUID ROW.
C
C  BOUNDARIES
C   INLET  X=0     : FULLY DEVELOPED PARABOLIC U (DISCRETE FLOW RATE
C                    = UMEAN*HCH EXACTLY), T = TIN
C   OUTLET X=XLEN  : U EXTRAPOLATED AND SCALED FOR GLOBAL MASS BALANCE,
C                    NO DIFFUSION ACROSS THE FACE (GAM=0), T(L1)=T(L2)
C   SOLID ENDS, BOTTOM Y=0 : ADIABATIC (INLET FACE TOO WHEN UMEAN = 0)
C   TOP CHANNEL WALL       : NO SLIP; ADIABATIC (KTOP=0) OR T=TTOP (1)
C   TS = 0 (VERIFICATION)  : NO SOLID; UNIFORM HEAT FLUX INTO THE FLUID
C                    THROUGH Y=0 OVER XQ1..XQ2 (SOURCE IN FIRST ROW)
C  VISCOSITY: CONSTANT (KMU=0) OR VOGEL MU = VA*EXP(VB/(T+273.15-VC))
C  TRANSIENT (NTSTEP>0): STEP 1 = STEADY SOLUTION AT LOAD(T=0). LATER
C   STEPS: IMPLICIT EULER FOR T ONLY, FLOW FIELD FROZEN (KSOLVE(1)=0),
C   HEAT LOAD = QTOT * PIECEWISE-LINEAR FACTOR TABLE.
C  CONVECTION SCHEME: USE KSCHEME = 2, 3 OR 4 (THE OUTFLOW TREATMENT
C   USES DIFF = 0, FOR WHICH THE CENTRAL SCHEME GIVES NEGATIVE COEFFS).
C
C  INPUT 'case.in' (ONE RECORD PER LINE, TRAILING TEXT IGNORED):
C   XQ1 XQ2 XLEN | NX1 NX2 NX3 | TQ TS HCH | NYQ NYS NYF | PWS PWF |
C   QTOT | CONDQ RHOCQ | CONDS RHOCS | RHOF CPF CONDF VISF |
C   KMU VA VB VC | UMEAN TIN | KTOP TTOP | KINIT |
C   NREPT RLXUV RLXP RLXT NTSWP KSCHEME | TOL | NTSTEP DTT NSNAP |
C   NLOAD, THEN NLOAD LINES "TIME FACTOR"
C=======================================================================
      SUBROUTINE USER
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
      DIMENSION UPREV(NI,NJ),VPREV(NI,NJ),TPREV(NI,NJ)
      DIMENSION T(NI,NJ),CND(NI,NJ),QVOL(NI,NJ),RHOC(NI,NJ)
      DIMENSION TLD(500),FLD(500),UIN(NJ)
      EQUIVALENCE (F(1,1,5),T(1,1))
      SAVE
C-----------------------------------------------------------------------
      ENTRY GRID
      OPEN(11,FILE='case.in',STATUS='OLD')
      READ(11,*) XQ1,XQ2,XLEN
      READ(11,*) NX1,NX2,NX3
      READ(11,*) TQ,TS,HCH
      READ(11,*) NYQ,NYS,NYF
      READ(11,*) PWS,PWF
      READ(11,*) QTOT
      READ(11,*) CONDQ,RHOCQ
      READ(11,*) CONDS,RHOCS
      READ(11,*) RHOF,CPF,CONDF,VISF
      READ(11,*) KMU,VA,VB,VC
      READ(11,*) UMEAN,TIN
      READ(11,*) KTOP,TTOP
      READ(11,*) KINIT
      READ(11,*) NREPT,RLXUV,RLXP,RLXT,NTSWP,KSCHEME
      READ(11,*) TOL
      READ(11,*) NTSTEP,DTT,NSNAP
      READ(11,*) NLOAD
      IF(NLOAD.LT.1 .OR. NLOAD.GT.500) THEN
         WRITE(*,*) 'NLOAD MUST BE 1..500'
         STOP 2
      ENDIF
      DO 1 K=1,NLOAD
         READ(11,*) TLD(K),FLD(K)
    1 CONTINUE
      CLOSE(11)
      IF(MOD(NYF,2).NE.0) THEN
         WRITE(*,*) 'NYF MUST BE EVEN'
         STOP 2
      ENDIF
      NYSOL=0
      IF(TS.GT.0.0D0) NYSOL=NYQ+NYS
      IF(NX1+NX2+NX3+2.GT.NI .OR. NYSOL+NYF+2.GT.NJ) THEN
         WRITE(*,*) 'GRID TOO LARGE FOR PARAM.FOR (NI,NJ)=',NI,NJ
         STOP 2
      ENDIF
C     X ZONES: UPSTREAM, HEATED SPAN, DOWNSTREAM (UNIFORM IN EACH ZONE,
C     SO THE HEATED-SPAN EDGES ARE ALWAYS CONTROL-VOLUME FACES)
      NZX=0
      IF(NX1.GT.0) THEN
         NZX=NZX+1
         NCVX(NZX)=NX1
         XZONE(NZX)=XQ1
         POWRX(NZX)=1.0D0
      ENDIF
      NZX=NZX+1
      NCVX(NZX)=NX2
      XZONE(NZX)=XQ2-XQ1
      POWRX(NZX)=1.0D0
      IF(NX3.GT.0) THEN
         NZX=NZX+1
         NCVX(NZX)=NX3
         XZONE(NZX)=XLEN-XQ2
         POWRX(NZX)=1.0D0
      ENDIF
C     Y ZONES: SOURCE LAYER, REST OF SOLID (CLUSTERED TOWARD THE
C     INTERFACE), FLUID (TWO HALVES CLUSTERED TOWARD BOTH WALLS)
      NZY=0
      IF(TS.GT.0.0D0) THEN
         NZY=NZY+1
         NCVY(NZY)=NYQ
         YZONE(NZY)=TQ
         POWRY(NZY)=1.0D0
         IF(TS.GT.TQ .AND. NYS.GT.0) THEN
            NZY=NZY+1
            NCVY(NZY)=NYS
            YZONE(NZY)=TS-TQ
            POWRY(NZY)=-PWS
         ENDIF
      ENDIF
      NZY=NZY+1
      NCVY(NZY)=NYF/2
      YZONE(NZY)=0.5D0*HCH
      POWRY(NZY)=PWF
      NZY=NZY+1
      NCVY(NZY)=NYF/2
      YZONE(NZY)=0.5D0*HCH
      POWRY(NZY)=-PWF
      CALL GZFACE
      XL=XLEN
      YL=TS+HCH
      MODE=1
      RHOCON=RHOF
      NSTPS=1+NTSTEP
      KSOLVE(1)=1
      IF(UMEAN.LE.0.0D0) KSOLVE(1)=0
      KSOLVE(5)=1
      RELAX(1)=RLXUV
      RELAX(2)=RLXUV
      RELAX(NP)=RLXP
      RELAX(5)=RLXT
      DO 5 N=1,NFMAX
         NTIMES(N)=NTSWP
    5 CONTINUE
      OPEN(21,FILE='conv.dat',STATUS='UNKNOWN')
      WRITE(21,'(A)') '# ITER  RESMASS  DUVMAX  DTREL  EBAL'
      OPEN(26,FILE='hist.dat',STATUS='UNKNOWN')
      WRITE(26,'(A)') '# TIME LOADF QGEN QINT QOUT QCIN STOR EBAL'//
     1 ' TMAX XTMAX YTMAX TOUTB NIT'
      RETURN
C-----------------------------------------------------------------------
      ENTRY BEGIN
C     INDEX RANGES: SOLID ROWS J=2..JS, SOURCE ROWS J=2..JQ,
C     HEATED COLUMNS I=IQ1..IQ2
      IF(TS.GT.0.0D0) THEN
         JS=1+NYQ+NYS
         JQ=1+NYQ
      ELSE
         JS=1
         JQ=1
      ENDIF
      IQ1=2+NX1
      IQ2=1+NX1+NX2
      IF(TS.GT.0.0D0) THEN
         QV0=QTOT/((XQ2-XQ1)*TQ)
      ELSE
         QV0=QTOT/((XQ2-XQ1)*YCV(2))
      ENDIF
      DO 10 J=1,M1
      DO 10 I=1,L1
         ISOLID(I,J)=0
         CND(I,J)=CONDF
         RHOC(I,J)=RHOF*CPF
         QVOL(I,J)=0.0D0
         IF(J.LE.JS .AND. TS.GT.0.0D0) THEN
            ISOLID(I,J)=1
            CND(I,J)=CONDS
            RHOC(I,J)=RHOCS
            IF(J.LE.JQ .AND. I.GE.IQ1 .AND. I.LE.IQ2) THEN
               CND(I,J)=CONDQ
               RHOC(I,J)=RHOCQ
               IF(J.GE.2) QVOL(I,J)=QV0
            ENDIF
         ENDIF
         IF(TS.LE.0.0D0 .AND. J.EQ.2 .AND. I.GE.IQ1 .AND. I.LE.IQ2)
     1      QVOL(I,J)=QV0
   10 CONTINUE
C     INLET PROFILE, RESCALED SO THE DISCRETE FLOW RATE IS EXACT
      FLX=0.0D0
      DO 11 J=1,M1
         UIN(J)=0.0D0
         IF(J.GT.JS .AND. J.LT.M1) THEN
            XI=(Y(J)-YV(JS+1))/HCH
            UIN(J)=6.0D0*UMEAN*XI*(1.0D0-XI)
            FLX=FLX+UIN(J)*YCV(J)
         ENDIF
   11 CONTINUE
      DO 12 J=1,M1
         IF(FLX.GT.0.0D0) UIN(J)=UIN(J)*UMEAN*HCH/FLX
         U(2,J)=UIN(J)
         DO 12 I=3,L1
            U(I,J)=0.0D0
            IF(KINIT.EQ.1) U(I,J)=UIN(J)
   12 CONTINUE
      DO 13 J=1,M1
      DO 13 I=1,L1
         T(I,J)=TIN
         UPREV(I,J)=U(I,J)
         VPREV(I,J)=V(I,J)
         TPREV(I,J)=T(I,J)
   13 CONTINUE
      TPHYS=0.0D0
      FLOAD=FLD(1)
      NFAILT=0
      NITSUM=0
      RETURN
C-----------------------------------------------------------------------
      ENTRY DENSE
      DO 15 J=1,M1
      DO 15 I=1,L1
         RHO(I,J,1)=RHOF
         RHO(I,J,2)=RHOF
         RHO(I,J,3)=RHOF
         RHO(I,J,4)=RHOF
         RHO(I,J,5)=RHOC(I,J)
   15 CONTINUE
      RETURN
C-----------------------------------------------------------------------
      ENTRY GTIME
      IF(ISTEP.EQ.1) THEN
         TPHYS=0.0D0
      ELSE
         DT=DTT
         TPHYS=DBLE(ISTEP-1)*DTT
         KSOLVE(1)=0
         RELAX(5)=1.0D0
      ENDIF
C     PIECEWISE-LINEAR LOAD FACTOR (HELD CONSTANT OUTSIDE THE TABLE)
      FLOAD=FLD(NLOAD)
      IF(TPHYS.LE.TLD(1)) FLOAD=FLD(1)
      DO 17 K=2,NLOAD
         IF(TPHYS.GT.TLD(K-1) .AND. TPHYS.LE.TLD(K)) THEN
            W=(TPHYS-TLD(K-1))/(TLD(K)-TLD(K-1))
            FLOAD=(1.0D0-W)*FLD(K-1)+W*FLD(K)
         ENDIF
   17 CONTINUE
      RETURN
C-----------------------------------------------------------------------
      ENTRY BOUND
C     GLOBAL MASS BALANCE AT THE OUTFLOW BOUNDARY
      FIN=0.0D0
      FOUT=0.0D0
      DO 20 J=JS+1,M2
         FIN=FIN+RHOF*U(2,J)*ARX(J)
         FOUT=FOUT+RHOF*U(L2,J)*ARX(J)
   20 CONTINUE
      DO 21 J=JS+1,M2
         IF(FOUT.GT.1.0D-12*FIN .AND. FIN.GT.0.0D0) THEN
            U(L1,J)=U(L2,J)*FIN/FOUT
         ELSE
            U(L1,J)=U(2,J)
         ENDIF
   21 CONTINUE
      DO 22 J=2,M1
         V(L1,J)=V(L2,J)
   22 CONTINUE
C     TEMPERATURE BOUNDARY VALUES
      DO 23 J=1,M1
         IF(ISOLID(1,J).EQ.1 .OR. UMEAN.LE.0.0D0) THEN
            T(1,J)=T(2,J)
         ELSE
            T(1,J)=TIN
         ENDIF
         T(L1,J)=T(L2,J)
   23 CONTINUE
      DO 24 I=1,L1
         IF(TS.GT.0.0D0) THEN
            T(I,1)=T(I,2)
         ELSE
C           WALL TEMPERATURE UNDER THE PRESCRIBED FLUX (OUTPUT ONLY)
            T(I,1)=T(I,2)+QVOL(I,2)*FLOAD*YCV(2)*YDIF(2)/CONDF
         ENDIF
         IF(KTOP.EQ.0) THEN
            T(I,M1)=T(I,M2)
         ELSE
            T(I,M1)=TTOP
         ENDIF
   24 CONTINUE
      RETURN
C-----------------------------------------------------------------------
      ENTRY GAMSOR
      IF(NF.EQ.1 .OR. NF.EQ.2) THEN
         DO 30 J=1,M1
         DO 30 I=1,L1
            IF(ISOLID(I,J).EQ.1) THEN
               GAM(I,J)=1.0D10*VISF
            ELSEIF(KMU.EQ.1) THEN
               GAM(I,J)=VA*EXP(VB/(T(I,J)+273.15D0-VC))
            ELSE
               GAM(I,J)=VISF
            ENDIF
   30    CONTINUE
         DO 31 J=JS+1,M1
            GAM(L1,J)=0.0D0
   31    CONTINUE
      ENDIF
C     BLOCKED-OFF SOLID: ZERO VELOCITY THROUGH A HUGE LINEARISED SINK
      IF(NF.EQ.1) THEN
         DO 32 J=2,M2
         DO 32 I=3,L2
            IF(ISOLID(I,J)+ISOLID(I-1,J).GT.0) AP(I,J)=-1.0D30
   32    CONTINUE
      ENDIF
      IF(NF.EQ.2) THEN
         DO 33 J=3,M2
         DO 33 I=2,L2
            IF(ISOLID(I,J)+ISOLID(I,J-1).GT.0) AP(I,J)=-1.0D30
   33    CONTINUE
      ENDIF
      IF(NF.EQ.5) THEN
         DO 34 J=1,M1
         DO 34 I=1,L1
            GAM(I,J)=CND(I,J)
   34    CONTINUE
         DO 35 I=1,L1
            GAM(I,1)=0.0D0
            IF(KTOP.EQ.0) GAM(I,M1)=0.0D0
   35    CONTINUE
         DO 36 J=1,M1
            IF(ISOLID(1,J).EQ.1 .OR. UMEAN.LE.0.0D0) GAM(1,J)=0.0D0
            GAM(L1,J)=0.0D0
   36    CONTINUE
         DO 37 J=2,M2
         DO 37 I=2,L2
            SC(I,J)=SC(I,J)+QVOL(I,J)*FLOAD
   37    CONTINUE
      ENDIF
      RETURN
C-----------------------------------------------------------------------
      ENTRY LC
      RETURN
C-----------------------------------------------------------------------
      ENTRY OUTPUT
      KSTOP=0
      NBAD=0
      DUV=0.0D0
      DT5=0.0D0
      TMX=-1.0D30
      DO 40 J=1,M1
      DO 40 I=1,L1
         IF(U(I,J).NE.U(I,J) .OR. ABS(U(I,J)).GT.1.0D30) NBAD=NBAD+1
         IF(V(I,J).NE.V(I,J) .OR. ABS(V(I,J)).GT.1.0D30) NBAD=NBAD+1
         IF(T(I,J).NE.T(I,J) .OR. ABS(T(I,J)).GT.1.0D30) NBAD=NBAD+1
         DUV=MAX(DUV,ABS(U(I,J)-UPREV(I,J)),ABS(V(I,J)-VPREV(I,J)))
         DT5=MAX(DT5,ABS(T(I,J)-TPREV(I,J)))
         TMX=MAX(TMX,T(I,J))
         UPREV(I,J)=U(I,J)
         VPREV(I,J)=V(I,J)
         TPREV(I,J)=T(I,J)
   40 CONTINUE
C     MAX() DROPS NaN ARGUMENTS, SO EVERY VALUE IS TESTED EXPLICITLY
      IF(NBAD.GT.0 .OR. DUV.NE.DUV .OR. DT5.NE.DT5) THEN
         WRITE(*,*) 'NON-FINITE SOLUTION AT STEP, ITER', ISTEP, ITER
         STOP 3
      ENDIF
      DUVMAX=DUV/MAX(UMEAN,1.0D-30)
      RESM=0.0D0
      IF(KSOLVE(1).EQ.1) RESM=SMAX/MAX(FIN,1.0D-30)
      DTREL=DT5/MAX(TMX-TIN,1.0D-6)
C     ENERGY BALANCE (W PER METRE DEPTH) FROM THE DISCRETE FLUXES OF THE
C     CURRENT ITERATE. T(L1,J)=T(L2,J) BY CONSTRUCTION, SO T(L2,J) IS USED.
C     QGEN : HEAT GENERATED          QINT : CONDUCTED ACROSS INTERFACE
C     QOUT : ENTHALPY CONVECTED OUT (REFERENCE TIN)
C     QCIN : CONDUCTED BACK THROUGH THE INLET (SCHEME COEFFICIENT)
C     QTOP : LOST THROUGH AN ISOTHERMAL TOP WALL   STOR : D(ENERGY)/DT
      QGEN=0.0D0
      STOR=0.0D0
      DO 41 J=2,M2
      DO 41 I=2,L2
         VOL=XCV(I)*YCV(J)
         QGEN=QGEN+QVOL(I,J)*FLOAD*VOL
         IF(ISTEP.GT.1) STOR=STOR+RHOC(I,J)*VOL*(T(I,J)-FOLD(I,J,5))/DT
   41 CONTINUE
      QOUT=0.0D0
      QCIN=0.0D0
      HOUT=0.0D0
      DO 42 J=JS+1,M2
         FLOW=ARX(J)*U(L1,J)*RHO(L1,J,5)
         QOUT=QOUT+FLOW*(T(L2,J)-TIN)
         HOUT=HOUT+FLOW
         FLOWI=ARX(J)*U(2,J)*RHO(1,J,5)
         DIFF=ARX(J)*CONDF/XDIF(2)
         CALL DIFLOW(KSCHEME,FLOWI,DIFF,ACOF)
         IF(UMEAN.GT.0.0D0) QCIN=QCIN+ACOF*(T(2,J)-TIN)
   42 CONTINUE
      TOUTB=TIN
      IF(HOUT.GT.0.0D0) TOUTB=TIN+QOUT/HOUT
      QTOP=0.0D0
      IF(KTOP.EQ.1) THEN
         DO 43 I=2,L2
            QTOP=QTOP+XCV(I)*CONDF*(T(I,M2)-TTOP)/YDIF(M1)
   43    CONTINUE
      ENDIF
      QINT=0.0D0
      IF(TS.GT.0.0D0) THEN
         DO 44 I=2,L2
            GS=CND(I,JS)
            GF=CND(I,JS+1)
            CI=2.0D0*GS*GF/(YCV(JS)*GF+YCV(JS+1)*GS)
            QINT=QINT+XCV(I)*CI*(T(I,JS)-T(I,JS+1))
   44    CONTINUE
      ELSE
         QINT=QGEN
      ENDIF
C     NORMALISED BY THE LARGEST TERM (ROUND-OFF FLOOR ~1E-10 OF IT)
      EBAL=(QGEN-QOUT-QCIN-QTOP-STOR)/
     1     MAX(ABS(QGEN),ABS(QOUT),ABS(STOR),1.0D-30)
C     PEAK SOLID TEMPERATURE (PEAK FLUID TEMPERATURE IN VERIFICATION MODE)
      TMAXS=-1.0D30
      JTOP=JS
      IF(TS.LE.0.0D0) JTOP=M2
      DO 45 J=2,JTOP
      DO 45 I=2,L2
         IF(T(I,J).GT.TMAXS) THEN
            TMAXS=T(I,J)
            XTM=X(I)
            YTM=Y(J)
         ENDIF
   45 CONTINUE
      IF(ISTEP.EQ.1 .AND. (MOD(ITER,20).EQ.0 .OR. ITER.LE.10))
     1   WRITE(21,'(I8,1P,4E14.5)') ITER,RESM,DUVMAX,DTREL,EBAL
      IF(ISTEP.EQ.1) THEN
         IF(ITER.GT.20 .AND. RESM.LT.TOL .AND. DUVMAX.LT.TOL
     1      .AND. DTREL.LT.TOL .AND. ABS(EBAL).LT.TOL) KSTOP=1
      ELSE
         IF(ITER.GE.2 .AND. DTREL.LT.TOL .AND. ABS(EBAL).LT.1.0D-7)
     1      KSTOP=1
      ENDIF
      NITER=ITER
      RETURN
C-----------------------------------------------------------------------
      ENTRY OUPT1
      IF(KSTOP.EQ.0) NFAILT=NFAILT+1
      NITSUM=NITSUM+NITER
      WRITE(26,'(1P,12E16.8,I8)') TPHYS,FLOAD,QGEN,QINT,QOUT,QCIN,
     1  STOR,EBAL,TMAXS,XTM,YTM,TOUTB,NITER
      IF(ISTEP.EQ.1) THEN
         IF(KSTOP.EQ.0) WRITE(*,*) 'STEADY STEP NOT CONVERGED'
         NCONV1=KSTOP
         NIT1=NITER
         CLOSE(21)
         RESM1=RESM
         DUV1=DUVMAX
         DTR1=DTREL
         EBAL1=EBAL
         QGEN1=QGEN
         QINT1=QINT
         QOUT1=QOUT
         QCIN1=QCIN
         QTOP1=QTOP
         TMAX1=TMAXS
         XTM1=XTM
         YTM1=YTM
         TOUT1=TOUTB
         OPEN(22,FILE='u.dat',STATUS='UNKNOWN')
         WRITE(22,'(A)') '# XU  Y  U   (I=2..L1, J=1..M1)'
         DO 50 J=1,M1
         DO 50 I=2,L1
            WRITE(22,'(1P,3E24.15)') XU(I),Y(J),U(I,J)
   50    CONTINUE
         CLOSE(22)
         OPEN(23,FILE='v.dat',STATUS='UNKNOWN')
         WRITE(23,'(A)') '# X  YV  V   (I=1..L1, J=2..M1)'
         DO 51 J=2,M1
         DO 51 I=1,L1
            WRITE(23,'(1P,3E24.15)') X(I),YV(J),V(I,J)
   51    CONTINUE
         CLOSE(23)
         OPEN(24,FILE='t.dat',STATUS='UNKNOWN')
         WRITE(24,'(A)') '# X  Y  T   (I=1..L1, J=1..M1)'
         DO 52 J=1,M1
         DO 52 I=1,L1
            WRITE(24,'(1P,3E24.15)') X(I),Y(J),T(I,J)
   52    CONTINUE
         CLOSE(24)
         OPEN(28,FILE='p.dat',STATUS='UNKNOWN')
         WRITE(28,'(A)') '# X Y P  (I=2..L2, J=2..M2; SOLID ROWS = 0)'
         DO 53 J=2,M2
         DO 53 I=2,L2
            PP=P(I,J)
            IF(ISOLID(I,J).EQ.1) PP=0.0D0
            WRITE(28,'(1P,3E24.15)') X(I),Y(J),PP
   53    CONTINUE
         CLOSE(28)
         OPEN(29,FILE='geom.dat',STATUS='UNKNOWN')
         WRITE(29,'(A)') '# X Y ISOLID K RHOC QVOL MU  (ALL NODES)'
         DO 54 J=1,M1
         DO 54 I=1,L1
            VMU=VISF
            IF(KMU.EQ.1) VMU=VA*EXP(VB/(T(I,J)+273.15D0-VC))
            WRITE(29,'(1P,2E24.15,I3,4E16.8)') X(I),Y(J),ISOLID(I,J),
     1         CND(I,J),RHOC(I,J),QVOL(I,J),VMU
   54    CONTINUE
         CLOSE(29)
      ENDIF
      IF(ISTEP.GT.1 .AND. NSNAP.GT.0) THEN
         IF(MOD(ISTEP-1,NSNAP).EQ.0) THEN
            WRITE(SAVEF,'(A,I5.5,A)') 'snap_',ISTEP-1,'.dat'
            OPEN(27,FILE=SAVEF,STATUS='UNKNOWN')
            DO 46 J=1,M1
            DO 46 I=1,L1
               WRITE(27,'(1P,E17.9)') T(I,J)
   46       CONTINUE
            CLOSE(27)
         ENDIF
      ENDIF
      IF(ISTEP.EQ.NSTPS) THEN
         OPEN(25,FILE='summary.dat',STATUS='UNKNOWN')
         WRITE(25,*) 'NX ',L1-2
         WRITE(25,*) 'NY ',M1-2
         WRITE(25,*) 'ITERATIONS ',NIT1
         WRITE(25,*) 'CONVERGED ',NCONV1
         WRITE(25,*) 'RESMASS ',RESM1
         WRITE(25,*) 'DUVMAX ',DUV1
         WRITE(25,*) 'DTREL ',DTR1
         WRITE(25,*) 'EBAL ',EBAL1
         WRITE(25,*) 'QGEN ',QGEN1
         WRITE(25,*) 'QINT ',QINT1
         WRITE(25,*) 'QOUT ',QOUT1
         WRITE(25,*) 'QCIN ',QCIN1
         WRITE(25,*) 'QTOP ',QTOP1
         WRITE(25,*) 'TMAX ',TMAX1
         WRITE(25,*) 'XTMAX ',XTM1
         WRITE(25,*) 'YTMAX ',YTM1
         WRITE(25,*) 'TOUTB ',TOUT1
         WRITE(25,*) 'NTSTEP ',NTSTEP
         WRITE(25,*) 'NFAILT ',NFAILT-(1-NCONV1)
         WRITE(25,*) 'NITSUM ',NITSUM
         CLOSE(25)
         CLOSE(26)
      ENDIF
      RETURN
      END
