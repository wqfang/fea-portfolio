C=======================================================================
C     UMAT: finite-strain viscoelasticity, Neo-Hookean + Prony series
C
C     Instantaneous response: compressible Neo-Hookean, Abaqus form
C       U0 = C10 (I1bar - 3) + (J - 1)**2 / D1
C     Relaxation: the deviatoric (isochoric) stress relaxes with a Prony
C     series g(t) = 1 - sum_i g_i (1 - exp(-t/tau_i)); the volumetric
C     stress is elastic. Long-term modulus: C10 (1 - sum_i g_i).
C
C     PROPS(1) = C10 (instantaneous), PROPS(2) = D1,
C     PROPS(3), PROPS(4) = g_1, tau_1;  PROPS(5), PROPS(6) = g_2, tau_2 ...
C     NPRONY = (NPROPS - 2) / 2, at most MAXP.
C     STATEV: h_1 ... h_N (6 each), then S0 at the start of the
C     increment (6); NSTATV >= 6 (NPRONY + 1). Symmetric tensors stored
C     11, 22, 33, 12, 13, 23 (tensor, not engineering, components).
C
C     Formulation: the Abaqus finite-strain viscoelasticity model
C     (Abaqus Theory Manual), with relaxation in shear only:
C       tau = tau_vol + tau0_D - dev[ Fbar (sum_i h_i) Fbar^T ]
C       h_i(t) = int_0^t (g_i/tau_i) exp(-(t-s)/tau_i) S0(s) ds
C     where Fbar = J**(-1/3) F and
C       S0 = Fbar^-1 tau0_D Fbar^-T = 2 C10 [I - I1bar/3 Cbar**(-1)]
C     is the instantaneous deviatoric Kirchhoff stress pulled back with
C     Fbar (a function of Cbar only). h_i lives in the reference
C     configuration, so it is unaffected by rigid rotation. Pushing it
C     forward with Fbar (not F) and taking dev[] are what Abaqus does;
C     the textbook Simo (1987) form, F h F^T without dev[], has the
C     same instantaneous and long-term limits but differs while the
C     stress or the volume changes (see README).
C     Over an increment S0 is taken as linear in time, for which the
C     update is exact (x = DTIME/tau_i, r = (1-e^-x)/x):
C       h_i(n+1) = e^-x h_i(n) + g_i (r - e^-x) S0(n)
C                + g_i (1 - r) S0(n+1)
C     so tau = tau_vol + (1 - A) tau0_D - dev(T), A = sum g_i (1-r),
C     T = Fbar H Fbar^T, H = sum_i [e^-x h_i(n) + g_i (r - e^-x) S0(n)]
C     fixed during the increment.
C
C     Tangent: (1/J) x Jaumann tangent of tau. T is the push-forward of
C     a fixed tensor by Fbar, so the Jaumann tangent of dev(T) is
C       1/2 (d_ik T_jl + T_ik d_jl + d_il T_jk + T_il d_jk)
C       - 2/3 (T_ij d_kl + d_ij T_kl) + 2/9 tr(T) d_ij d_kl
C     (the deviatoric Neo-Hookean tangent with T in place of 2 C10
C     Bbar), and DDSDDE = [(1 - A) C_iso + C_vol - that term] / J.
C
C     Output frame
C       Abaqus (default): global frame, G = F.
C       CalculiX (-DCCX_COROT, material name ABAQUSNL...): corotated
C         frame, G = U (right stretch), since R^T F X F^T R = U X U for
C         any X. See umat_neohooke.f.
C
C     Voigt order 11, 22, 33, 12, 13, 23; engineering shear strains in
C     DDSDDE columns 4-6.
C=======================================================================
      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4 CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,JSTEP,KINC)
C
      INCLUDE 'ABA_PARAM.INC'
C
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(*),
     1 DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2 STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3 PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3),
     4 JSTEP(4)
C
      PARAMETER (MAXP = 10)
      DIMENSION GG(3,3), BB(3,3), DLT(3,3), TAU(3,3), CC(3,3),
     1 CI(3,3), S0(3,3), S0N(3,3), HS(3,3), TT(3,3), HI(3,3),
     2 AI(MAXP), BI(MAXP), EI(MAXP)
      INTEGER IV(6), JV(6)
      DATA IV /1,2,3,1,1,2/, JV /1,2,3,2,3,3/
C
      C10 = PROPS(1)
      D1  = PROPS(2)
      NP  = (NPROPS - 2)/2
      IF (NP .GT. MAXP .OR. NSTATV .LT. 6*(NP + 1)) THEN
        WRITE(*,*) 'UMAT_VISCO: need NPRONY <= ', MAXP,
     1             ' and NSTATV >= 6*(NPRONY+1); got ', NP, NSTATV
        STOP
      END IF
C
      DO I = 1, 3
        DO J = 1, 3
          DLT(I,J) = 0.D0
        END DO
        DLT(I,I) = 1.D0
      END DO
C
C     J = det F
      DET = DFGRD1(1,1)*(DFGRD1(2,2)*DFGRD1(3,3)
     1                  -DFGRD1(2,3)*DFGRD1(3,2))
     2    - DFGRD1(1,2)*(DFGRD1(2,1)*DFGRD1(3,3)
     3                  -DFGRD1(2,3)*DFGRD1(3,1))
     4    + DFGRD1(1,3)*(DFGRD1(2,1)*DFGRD1(3,2)
     5                  -DFGRD1(2,2)*DFGRD1(3,1))
      IF (DET .LE. 0.D0) THEN
        PNEWDT = 0.25D0
        RETURN
      END IF
      SCALE = DET**(-2.D0/3.D0)
C
C     C = F^T F, its inverse, and S0 = 2 C10 (I - I1bar/3 Cbar^-1),
C     with Cbar^-1 = J^(2/3) C^-1 (frame independent)
      DO I = 1, 3
        DO J = 1, 3
          SUM = 0.D0
          DO K = 1, 3
            SUM = SUM + DFGRD1(K,I)*DFGRD1(K,J)
          END DO
          CC(I,J) = SUM
        END DO
      END DO
      CALL INV33(CC, CI, DETC)
      TRBAR = SCALE*(CC(1,1) + CC(2,2) + CC(3,3))
      DO I = 1, 3
        DO J = 1, 3
          S0(I,J) = 2.D0*C10*(DLT(I,J) - TRBAR/3.D0*CI(I,J)/SCALE)
        END DO
      END DO
C
C     Push-forward tensor G: F (Abaqus) or U = sqrt(C) (CalculiX)
#ifdef CCX_COROT
      CALL SQRT33(CC, GG)
#else
      DO I = 1, 3
        DO J = 1, 3
          GG(I,J) = DFGRD1(I,J)
        END DO
      END DO
#endif
C     Bbar = J^(-2/3) G G^T (= Cbar when G = U)
      DO I = 1, 3
        DO J = 1, 3
          SUM = 0.D0
          DO K = 1, 3
            SUM = SUM + GG(I,K)*GG(J,K)
          END DO
          BB(I,J) = SCALE*SUM
        END DO
      END DO
      TRB = BB(1,1) + BB(2,2) + BB(3,3)
C
C     Prony coefficients for this increment
      ASUM = 0.D0
      DO IP = 1, NP
        GI = PROPS(1 + 2*IP)
        TI = PROPS(2 + 2*IP)
        X = DTIME/TI
        EI(IP) = EXP(-X)
        IF (X .LT. 1.D-4) THEN
          R = 1.D0 - X/2.D0 + X*X/6.D0 - X**3/24.D0
        ELSE
          R = (1.D0 - EI(IP))/X
        END IF
        AI(IP) = GI*(1.D0 - R)
        BI(IP) = GI*(R - EI(IP))
        ASUM = ASUM + AI(IP)
      END DO
C
C     S0 at the start of the increment
      DO M = 1, 6
        S0N(IV(M),JV(M)) = STATEV(6*NP + M)
        S0N(JV(M),IV(M)) = STATEV(6*NP + M)
      END DO
C
C     H = sum_i e^-x h_i(n) + B_i S0(n); store h_i(n+1)
      DO I = 1, 3
        DO J = 1, 3
          HS(I,J) = 0.D0
        END DO
      END DO
      DO IP = 1, NP
        DO M = 1, 6
          I = IV(M)
          J = JV(M)
          HOLD = EI(IP)*STATEV(6*(IP - 1) + M) + BI(IP)*S0N(I,J)
          HS(I,J) = HS(I,J) + HOLD
          IF (I .NE. J) HS(J,I) = HS(I,J)
          STATEV(6*(IP - 1) + M) = HOLD + AI(IP)*S0(I,J)
        END DO
      END DO
      DO M = 1, 6
        STATEV(6*NP + M) = S0(IV(M),JV(M))
      END DO
C
C     T = Gbar H Gbar^T = J^(-2/3) G H G^T
      DO I = 1, 3
        DO J = 1, 3
          SUM = 0.D0
          DO K = 1, 3
            SUM = SUM + HS(I,K)*GG(J,K)
          END DO
          HI(I,J) = SUM
        END DO
      END DO
      DO I = 1, 3
        DO J = 1, 3
          SUM = 0.D0
          DO K = 1, 3
            SUM = SUM + GG(I,K)*HI(K,J)
          END DO
          TT(I,J) = SCALE*SUM
        END DO
      END DO
C
C     Kirchhoff stress, then Cauchy = Kirchhoff / J
      PVOL = 2.D0/D1*DET*(DET - 1.D0)
      FAC = 1.D0 - ASUM
      TRT = TT(1,1) + TT(2,2) + TT(3,3)
      DO I = 1, 3
        DO J = 1, 3
          TAU(I,J) = FAC*2.D0*C10*(BB(I,J) - TRB/3.D0*DLT(I,J))
     1             + PVOL*DLT(I,J) - (TT(I,J) - TRT/3.D0*DLT(I,J))
        END DO
      END DO
      DO M = 1, NTENS
        STRESS(M) = TAU(IV(M),JV(M))/DET
      END DO
C
C     Tangent: (1/J) x Jaumann tangent of tau
      EVOL = 2.D0/D1*DET*(2.D0*DET - 1.D0)
      DO M = 1, NTENS
        I = IV(M)
        J = JV(M)
        DO N = 1, NTENS
          K = IV(N)
          L = JV(N)
          DDSDDE(M,N) = (FAC*2.D0*C10*(
     1        0.5D0*(DLT(I,K)*BB(J,L) + BB(I,K)*DLT(J,L)
     2             + DLT(I,L)*BB(J,K) + BB(I,L)*DLT(J,K))
     3      - 2.D0/3.D0*(BB(I,J)*DLT(K,L) + DLT(I,J)*BB(K,L))
     4      + 2.D0/9.D0*TRB*DLT(I,J)*DLT(K,L))
     5      + EVOL*DLT(I,J)*DLT(K,L)
     6      - 0.5D0*(DLT(I,K)*TT(J,L) + TT(I,K)*DLT(J,L)
     7             + DLT(I,L)*TT(J,K) + TT(I,L)*DLT(J,K))
     8      + 2.D0/3.D0*(TT(I,J)*DLT(K,L) + DLT(I,J)*TT(K,L))
     9      - 2.D0/9.D0*TRT*DLT(I,J)*DLT(K,L))/DET
        END DO
      END DO
C
C     Instantaneous elastic energy density (not the free energy of the
C     relaxed state; for output only)
      SSE = C10*(TRB - 3.D0) + (DET - 1.D0)**2/D1
      RETURN
      END
C
C-----------------------------------------------------------------------
C     Inverse of a 3x3 matrix
C-----------------------------------------------------------------------
      SUBROUTINE INV33(A, AINV, DETA)
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION A(3,3), AINV(3,3)
      DETA = A(1,1)*(A(2,2)*A(3,3) - A(2,3)*A(3,2))
     1     - A(1,2)*(A(2,1)*A(3,3) - A(2,3)*A(3,1))
     2     + A(1,3)*(A(2,1)*A(3,2) - A(2,2)*A(3,1))
      AINV(1,1) = (A(2,2)*A(3,3) - A(2,3)*A(3,2))/DETA
      AINV(1,2) = (A(1,3)*A(3,2) - A(1,2)*A(3,3))/DETA
      AINV(1,3) = (A(1,2)*A(2,3) - A(1,3)*A(2,2))/DETA
      AINV(2,1) = (A(2,3)*A(3,1) - A(2,1)*A(3,3))/DETA
      AINV(2,2) = (A(1,1)*A(3,3) - A(1,3)*A(3,1))/DETA
      AINV(2,3) = (A(1,3)*A(2,1) - A(1,1)*A(2,3))/DETA
      AINV(3,1) = (A(2,1)*A(3,2) - A(2,2)*A(3,1))/DETA
      AINV(3,2) = (A(1,2)*A(3,1) - A(1,1)*A(3,2))/DETA
      AINV(3,3) = (A(1,1)*A(2,2) - A(1,2)*A(2,1))/DETA
      RETURN
      END
C
C-----------------------------------------------------------------------
C     U = sqrt(C) for symmetric positive definite C (cyclic Jacobi)
C-----------------------------------------------------------------------
      SUBROUTINE SQRT33(C, U)
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION C(3,3), U(3,3), A(3,3), V(3,3)
      DO I = 1, 3
        DO J = 1, 3
          A(I,J) = C(I,J)
          V(I,J) = 0.D0
        END DO
        V(I,I) = 1.D0
      END DO
      DO ISWEEP = 1, 50
        OFF = A(1,2)**2 + A(1,3)**2 + A(2,3)**2
        DIAG = A(1,1)**2 + A(2,2)**2 + A(3,3)**2
        IF (OFF .LE. 1.D-30*DIAG) GOTO 100
        DO IP = 1, 2
          DO IQ = IP + 1, 3
            IF (A(IP,IQ) .NE. 0.D0) THEN
              THETA = (A(IQ,IQ) - A(IP,IP))/(2.D0*A(IP,IQ))
              T = SIGN(1.D0, THETA)/(ABS(THETA) + SQRT(THETA**2 + 1.D0))
              CS = 1.D0/SQRT(T*T + 1.D0)
              SN = T*CS
              DO K = 1, 3
                AKP = A(K,IP)
                AKQ = A(K,IQ)
                A(K,IP) = CS*AKP - SN*AKQ
                A(K,IQ) = SN*AKP + CS*AKQ
              END DO
              DO K = 1, 3
                APK = A(IP,K)
                AQK = A(IQ,K)
                A(IP,K) = CS*APK - SN*AQK
                A(IQ,K) = SN*APK + CS*AQK
              END DO
              DO K = 1, 3
                VKP = V(K,IP)
                VKQ = V(K,IQ)
                V(K,IP) = CS*VKP - SN*VKQ
                V(K,IQ) = SN*VKP + CS*VKQ
              END DO
            END IF
          END DO
        END DO
      END DO
  100 CONTINUE
      DO I = 1, 3
        DO J = 1, 3
          SUM = 0.D0
          DO K = 1, 3
            SUM = SUM + V(I,K)*SQRT(A(K,K))*V(J,K)
          END DO
          U(I,J) = SUM
        END DO
      END DO
      RETURN
      END
