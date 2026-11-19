C=======================================================================
C  USER MODULE FOR FVM-CD-SOLVER-2D : DIFFERENTIALLY HEATED SQUARE
C  CAVITY (DE VAHL DAVIS 1983 BENCHMARK)
C
C  NEW FILE (NOT PART OF THE PROFESSOR-PROVIDED SOURCE). WRITTEN FOR
C  THIS PROJECT. REQUIRES SOLVER PATCH CD-01 ONLY
C  FOR SELECTING KSCHEME.
C
C  NONDIMENSIONAL FORM (LENGTH L, VELOCITY KAPPA/L, T=(T*-TC)/(TH-TC)):
C    DIV U = 0
C    U.GRAD U = -GRAD P + PR LAP U + RA PR (T - 1/2) J
C    U.GRAD T = LAP T
C  => RHO = 1 FOR ALL EQUATIONS, GAM = PR FOR U,V, GAM = 1 FOR T (NF=5)
C  BCs : T=1 ON X=0 (HOT), T=0 ON X=1 (COLD), DT/DY=0 ON Y=0,1,
C        NO SLIP EVERYWHERE.
C  ADIABATIC WALLS: GAM(T)=0 ON THE TOP/BOTTOM BOUNDARY NODES, WHICH THE
C  SOLVER USES FOR THE WALL-FACE DIFFUSION COEFFICIENT (ZERO FLUX).
C  BUOYANCY: SOURCE IN THE V EQUATION (NF=2), T INTERPOLATED TO THE
C  V-FACE YV(J) WITH THE SOLVER'S OWN WEIGHTS FY(J), FYM(J).
C  THE -1/2 REFERENCE ONLY SHIFTS THE HYDROSTATIC PRESSURE.
C
C  INPUT 'case.in' (ONE PER LINE): RA, PR, NCV (EVEN), POWER (WALL
C  CLUSTERING EXPONENT >=1, 1 = UNIFORM), NREPT, RELAX UV, RELAX P,
C  RELAX T, NTIMES, TOL, KSCHEME
C=======================================================================
      SUBROUTINE USER
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
      DIMENSION UPREV(NI,NJ),VPREV(NI,NJ),TPREV(NI,NJ)
      DIMENSION T(NI,NJ)
      EQUIVALENCE (F(1,1,5),T(1,1))
      SAVE
C-----------------------------------------------------------------------
      ENTRY GRID
      OPEN(11,FILE='case.in',STATUS='OLD')
      READ(11,*) RA
      READ(11,*) PR
      READ(11,*) NCV
      READ(11,*) POWER
      READ(11,*) NREPT
      READ(11,*) RLXUV
      READ(11,*) RLXP
      READ(11,*) RLXT
      READ(11,*) NTSWP
      READ(11,*) TOL
      READ(11,*) KSCHEME
      CLOSE(11)
      IF(NCV+2.GT.NI .OR. NCV+2.GT.NJ .OR. MOD(NCV,2).NE.0) THEN
         WRITE(*,*) 'NCV MUST BE EVEN AND <=', NI-2
         STOP 2
      ENDIF
      XL=1.0D0
      YL=1.0D0
C     TWO ZONES PER DIRECTION, CLUSTERED TOWARD BOTH WALLS
      NZX=2
      NZY=2
      DO 3 NZ=1,2
         NCVX(NZ)=NCV/2
         NCVY(NZ)=NCV/2
         XZONE(NZ)=0.5D0
         YZONE(NZ)=0.5D0
    3 CONTINUE
      POWRX(1)=POWER
      POWRX(2)=-POWER
      POWRY(1)=POWER
      POWRY(2)=-POWER
      CALL GZFACE
      MODE=1
      RHOCON=1.0D0
      NSTPS=1
      KSOLVE(1)=1
      KSOLVE(5)=1
      RELAX(1)=RLXUV
      RELAX(2)=RLXUV
      RELAX(NP)=RLXP
      RELAX(5)=RLXT
      DO 5 N=1,NFMAX
         NTIMES(N)=NTSWP
    5 CONTINUE
      OPEN(21,FILE='conv.dat',STATUS='UNKNOWN')
      WRITE(21,'(A)') '# ITER  RESMASS  DUVMAX  DTMAX'
      RETURN
C-----------------------------------------------------------------------
      ENTRY BEGIN
C     START FROM PURE CONDUCTION, FLUID AT REST
      DO 10 J=1,M1
      DO 10 I=1,L1
         T(I,J)=1.0D0-X(I)
         UPREV(I,J)=0.0D0
         VPREV(I,J)=0.0D0
         TPREV(I,J)=T(I,J)
   10 CONTINUE
      RETURN
C-----------------------------------------------------------------------
      ENTRY DENSE
      RETURN
C-----------------------------------------------------------------------
      ENTRY GTIME
      RETURN
C-----------------------------------------------------------------------
      ENTRY BOUND
      DO 20 J=1,M1
         T(1,J)=1.0D0
         T(L1,J)=0.0D0
   20 CONTINUE
C     ADIABATIC WALL VALUES (FOR OUTPUT ONLY; FLUX IS ZERO VIA GAM=0)
      DO 21 I=2,L2
         T(I,1)=T(I,2)
         T(I,M1)=T(I,M2)
   21 CONTINUE
      RETURN
C-----------------------------------------------------------------------
      ENTRY GAMSOR
      IF(NF.EQ.1 .OR. NF.EQ.2) THEN
         DO 30 J=1,M1
         DO 30 I=1,L1
            GAM(I,J)=PR
   30    CONTINUE
      ENDIF
      IF(NF.EQ.2) THEN
         DO 31 J=3,M2
         DO 31 I=2,L2
            TF=FY(J)*T(I,J)+FYM(J)*T(I,J-1)
            SC(I,J)=SC(I,J)+RA*PR*(TF-0.5D0)
   31    CONTINUE
      ENDIF
      IF(NF.EQ.5) THEN
         DO 32 J=1,M1
         DO 32 I=1,L1
            GAM(I,J)=1.0D0
   32    CONTINUE
         DO 33 I=1,L1
            GAM(I,1)=0.0D0
            GAM(I,M1)=0.0D0
   33    CONTINUE
      ENDIF
      RETURN
C-----------------------------------------------------------------------
      ENTRY LC
      RETURN
C-----------------------------------------------------------------------
      ENTRY OUTPUT
      KSTOP=0
      DUV=0.0D0
      DT5=0.0D0
      VSC=1.0D-12
      NBAD=0
C     MAX() DROPS NaN ARGUMENTS: TEST EVERY VALUE EXPLICITLY (SEE CAVITY)
      DO 40 J=1,M1
      DO 40 I=1,L1
         IF(U(I,J).NE.U(I,J) .OR. ABS(U(I,J)).GT.1.0D30) NBAD=NBAD+1
         IF(V(I,J).NE.V(I,J) .OR. ABS(V(I,J)).GT.1.0D30) NBAD=NBAD+1
         IF(T(I,J).NE.T(I,J) .OR. ABS(T(I,J)).GT.1.0D30) NBAD=NBAD+1
         DUV=MAX(DUV,ABS(U(I,J)-UPREV(I,J)),ABS(V(I,J)-VPREV(I,J)))
         DT5=MAX(DT5,ABS(T(I,J)-TPREV(I,J)))
         VSC=MAX(VSC,ABS(U(I,J)),ABS(V(I,J)))
         UPREV(I,J)=U(I,J)
         VPREV(I,J)=V(I,J)
         TPREV(I,J)=T(I,J)
   40 CONTINUE
      DUVMAX=DUV/VSC
      RESM=SMAX/(RHOCON*VSC*XL)
      IF(MOD(ITER,20).EQ.0 .OR. ITER.LE.10)
     1   WRITE(21,'(I8,1P,3E14.5)') ITER,RESM,DUVMAX,DT5
      IF(NBAD.GT.0 .OR. RESM.NE.RESM .OR. DUVMAX.NE.DUVMAX
     1   .OR. DT5.NE.DT5) THEN
         WRITE(*,*) 'NON-FINITE SOLUTION AT ITER', ITER
         STOP 3
      ENDIF
      IF(ITER.GT.20 .AND. RESM.LT.TOL .AND. DUVMAX.LT.TOL
     1   .AND. DT5.LT.TOL) KSTOP=1
      NITER=ITER
      RETURN
C-----------------------------------------------------------------------
      ENTRY OUPT1
      PREF=P(2,2)
      OPEN(22,FILE='u.dat',STATUS='UNKNOWN')
      WRITE(22,'(A)') '# XU  Y  U   (I=2..L1, J=1..M1)'
      DO 50 J=1,M1
      DO 50 I=2,L1
         WRITE(22,'(1P,3E24.15)') XU(I),Y(J),U(I,J)
   50 CONTINUE
      CLOSE(22)
      OPEN(23,FILE='v.dat',STATUS='UNKNOWN')
      WRITE(23,'(A)') '# X  YV  V   (I=1..L1, J=2..M1)'
      DO 51 J=2,M1
      DO 51 I=1,L1
         WRITE(23,'(1P,3E24.15)') X(I),YV(J),V(I,J)
   51 CONTINUE
      CLOSE(23)
      OPEN(24,FILE='t.dat',STATUS='UNKNOWN')
      WRITE(24,'(A)') '# X  Y  T   (I=1..L1, J=1..M1)'
      DO 52 J=1,M1
      DO 52 I=1,L1
         WRITE(24,'(1P,3E24.15)') X(I),Y(J),T(I,J)
   52 CONTINUE
      CLOSE(24)
      OPEN(25,FILE='summary.dat',STATUS='UNKNOWN')
      WRITE(25,*) 'RA ',RA
      WRITE(25,*) 'NCV ',NCV
      WRITE(25,*) 'KSCHEME ',KSCHEME
      WRITE(25,*) 'ITERATIONS ',NITER
      WRITE(25,*) 'CONVERGED ',KSTOP
      WRITE(25,*) 'RESMASS ',RESM
      WRITE(25,*) 'DUVMAX ',DUVMAX
      WRITE(25,*) 'DTMAX ',DT5
      CLOSE(25)
      CLOSE(21)
      RETURN
      END
