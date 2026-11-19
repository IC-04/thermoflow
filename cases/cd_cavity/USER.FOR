C=======================================================================
C  USER MODULE FOR FVM-CD-SOLVER-2D : LID-DRIVEN SQUARE CAVITY
C
C  NEW FILE (NOT PART OF THE PROFESSOR-PROVIDED SOURCE). WRITTEN FOR
C  THIS PROJECT. THE SOLVER IS USED UNCHANGED.
C
C  PHYSICS : STEADY 2D INCOMPRESSIBLE NAVIER-STOKES, CONSTANT PROPERTIES
C            RHO = 1, U_LID = 1, L = 1, MU = 1/RE  (NONDIMENSIONAL)
C  BCs     : NO SLIP ON X=0, X=1, Y=0; U = U_LID, V = 0 ON Y=1
C  INPUT   : FILE 'case.in' (LIST DIRECTED), ONE VALUE PER LINE:
C            RE, NCV (CVs PER DIRECTION), NREPT (MAX OUTER ITERATIONS),
C            RELAX U/V, RELAX P, NTIMES (TDMA SWEEPS), TOL, KSCHEME
C  OUTPUT  : 'u.dat', 'v.dat', 'p.dat' (STAGGERED ARRAYS WITH THEIR OWN
C            COORDINATES), 'conv.dat' (ITERATION HISTORY), 'summary.dat'
C  ENTRY POINTS REQUIRED BY THE SOLVER: GRID BEGIN DENSE GTIME BOUND
C  GAMSOR LC OUTPUT OUPT1
C=======================================================================
      SUBROUTINE USER
      INCLUDE 'PARAM.FOR'
      INCLUDE 'COMMON.FOR'
      DIMENSION UPREV(NI,NJ),VPREV(NI,NJ)
      SAVE
C-----------------------------------------------------------------------
      ENTRY GRID
      OPEN(11,FILE='case.in',STATUS='OLD')
      READ(11,*) RE
      READ(11,*) NCV
      READ(11,*) NREPT
      READ(11,*) RLXUV
      READ(11,*) RLXP
      READ(11,*) NTSWP
      READ(11,*) TOL
C     CONVECTION SCHEME (NEEDS PATCH CD-01): 1 CDS 2 UDS 3 HYBRID
C     4 POWER LAW (SOLVER DEFAULT) 5 EXPONENTIAL
      READ(11,*) KSCHEME
      CLOSE(11)
      IF(NCV+2.GT.NI .OR. NCV+2.GT.NJ) THEN
         WRITE(*,*) 'NCV EXCEEDS PARAM LIMIT', NI-2
         STOP 2
      ENDIF
      ULID=1.0D0
      XL=1.0D0
      YL=1.0D0
      NCVLX=NCV
      NCVLY=NCV
      POWERX=1.0D0
      POWERY=1.0D0
      CALL GFACE
      MODE=1
      RHOCON=1.0D0
      NSTPS=1
      KSOLVE(1)=1
      RELAX(1)=RLXUV
      RELAX(2)=RLXUV
      RELAX(NP)=RLXP
      DO 5 N=1,NFMAX
         NTIMES(N)=NTSWP
    5 CONTINUE
      OPEN(21,FILE='conv.dat',STATUS='UNKNOWN')
      WRITE(21,'(A)') '# ITER  RESMASS  DUVMAX'
      RETURN
C-----------------------------------------------------------------------
      ENTRY BEGIN
C     SETUP1 HAS ALREADY ZEROED U, V, P, PC; QUIESCENT START
      DO 10 J=1,M1
      DO 10 I=1,L1
         UPREV(I,J)=0.0D0
         VPREV(I,J)=0.0D0
   10 CONTINUE
      RETURN
C-----------------------------------------------------------------------
      ENTRY DENSE
C     CONSTANT DENSITY: RHO = RHOCON IS SET FOR ALL NF BY SETUP1
      RETURN
C-----------------------------------------------------------------------
      ENTRY GTIME
      RETURN
C-----------------------------------------------------------------------
      ENTRY BOUND
C     MOVING LID AT Y = YL (U NODES I=3..L2 LIE ON THE LID)
      DO 20 I=3,L2
         U(I,M1)=ULID
   20 CONTINUE
      RETURN
C-----------------------------------------------------------------------
      ENTRY GAMSOR
C     VISCOSITY FOR U AND V (INCLUDING BOUNDARY NODES, WHICH THE SOLVER
C     USES FOR WALL-ADJACENT FACES). NO SOURCES. NOTHING FOR NF=3.
      IF(NF.EQ.1 .OR. NF.EQ.2) THEN
         DO 30 J=1,M1
         DO 30 I=1,L1
            GAM(I,J)=1.0D0/RE
   30    CONTINUE
      ENDIF
      RETURN
C-----------------------------------------------------------------------
      ENTRY LC
      RETURN
C-----------------------------------------------------------------------
      ENTRY OUTPUT
C     SMAX = MAX |MASS IMBALANCE| OF A CV BEFORE THE VELOCITY CORRECTION
C     (COMPUTED BY THE SOLVER IN THE P' EQUATION), NORMALISED BY RHO*U*L.
C     DUVMAX = MAX CHANGE OF U OR V OVER ONE OUTER ITERATION / U_LID.
C     NOTE: MAX()/DMAX1() SILENTLY DROP NaN ARGUMENTS, SO A BLOWN-UP FIELD
C     WOULD GIVE ZERO "RESIDUALS" AND A FALSE CONVERGENCE. EVERY VALUE IS
C     THEREFORE TESTED EXPLICITLY (NBAD) BEFORE ANY CONVERGENCE DECISION.
      KSTOP=0
      DUVMAX=0.0D0
      NBAD=0
      DO 40 J=1,M1
      DO 40 I=1,L1
         IF(U(I,J).NE.U(I,J) .OR. ABS(U(I,J)).GT.1.0D30) NBAD=NBAD+1
         IF(V(I,J).NE.V(I,J) .OR. ABS(V(I,J)).GT.1.0D30) NBAD=NBAD+1
         DUVMAX=MAX(DUVMAX,ABS(U(I,J)-UPREV(I,J)),
     1              ABS(V(I,J)-VPREV(I,J)))
         UPREV(I,J)=U(I,J)
         VPREV(I,J)=V(I,J)
   40 CONTINUE
      DUVMAX=DUVMAX/ULID
      RESM=SMAX/(RHOCON*ULID*XL)
      IF(MOD(ITER,10).EQ.0 .OR. ITER.LE.10)
     1   WRITE(21,'(I8,1P,2E14.5)') ITER,RESM,DUVMAX
      IF(NBAD.GT.0 .OR. RESM.NE.RESM .OR. DUVMAX.NE.DUVMAX) THEN
         WRITE(*,*) 'NON-FINITE SOLUTION AT ITER', ITER
         STOP 3
      ENDIF
      IF(ITER.GT.10 .AND. RESM.LT.TOL .AND. DUVMAX.LT.TOL) KSTOP=1
      NITER=ITER
      RETURN
C-----------------------------------------------------------------------
      ENTRY OUPT1
C     REFERENCE PRESSURE: P AT THE FIRST INTERIOR CELL (SOLVER LEAVES
C     THE PRESSURE LEVEL FLOATING; ONLY DIFFERENCES ARE MEANINGFUL)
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
      OPEN(24,FILE='p.dat',STATUS='UNKNOWN')
      WRITE(24,'(A)') '# X  Y  P-PREF  (I=2..L2, J=2..M2)'
      DO 52 J=2,M2
      DO 52 I=2,L2
         WRITE(24,'(1P,3E24.15)') X(I),Y(J),P(I,J)-PREF
   52 CONTINUE
      CLOSE(24)
      OPEN(25,FILE='summary.dat',STATUS='UNKNOWN')
      WRITE(25,*) 'RE ',RE
      WRITE(25,*) 'NCV ',NCV
      WRITE(25,*) 'KSCHEME ',KSCHEME
      WRITE(25,*) 'ITERATIONS ',NITER
      WRITE(25,*) 'CONVERGED ',KSTOP
      WRITE(25,*) 'RESMASS ',RESM
      WRITE(25,*) 'DUVMAX ',DUVMAX
      CLOSE(25)
      CLOSE(21)
      RETURN
      END
