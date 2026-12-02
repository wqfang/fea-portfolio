C=======================================================================
C     UMAT: cohesive layer with damage (bilinear traction-separation)
C
C     The Abaqus cohesive law (*DAMAGE INITIATION, CRITERION=QUADS;
C     *DAMAGE EVOLUTION, TYPE=ENERGY, MIXED MODE BEHAVIOR=BK, linear
C     softening) on a thin solid layer whose thickness direction is
C     the 3-axis, so a CalculiX C3D8 layer can stand in for Abaqus
C     COH3D8 cohesive elements (CalculiX has none).
C
C     PROPS(1)  T0    thickness of the layer (mm)
C     PROPS(2)  KN    normal stiffness (N/mm^3)
C     PROPS(3)  KS    shear stiffness (N/mm^3), both directions
C     PROPS(4)  TN    normal strength (MPa)
C     PROPS(5)  TS    shear strength (MPa)
C     PROPS(6)  GIC   mode I fracture energy (N/mm)
C     PROPS(7)  GIIC  mode II fracture energy (N/mm)
C     PROPS(8)  ETA   Benzeggagh-Kenane exponent
C     PROPS(9)  EIP   in-plane modulus (MPa), small: like a cohesive
C                     element, the layer carries ~no in-plane stress
C     PROPS(10) VISC  viscous regularization time (s), 0 for none
C     STATEV(1) D     damage, never decreases
C     STATEV(2) DV    damage used for the stress (= D if VISC = 0)
C     STATEV(3)       largest initiation index (QUADS) so far
C     STATEV(4)       mode mix B at the end of the increment
C
C     Separation: the displacement jump across a uniformly deformed
C     layer, delta = T0 (F e3 - e3):
C       dn = T0 (F33 - 1), ds1 = T0 F13, ds2 = T0 F23
C     Law, K = diag(KN, KS, KS):
C       t = (1 - D) K delta; no damage on a compressive normal part
C       dm = sqrt(<dn>^2 + ds1^2 + ds2^2)
C       QUADS = (KN <dn>/TN)^2 + (KS ds/TS)^2, = 1 at initiation
C       dm0 = dm / sqrt(QUADS)     (initiation along this direction)
C       B = KS ds^2 / (KN <dn>^2 + KS ds^2)
C       GC = GIC + (GIIC - GIC) B^ETA
C       dmf = 2 GC / TEFF0, TEFF0 = effective traction at initiation
C       D = dmf (dm - dm0) / (dm (dmf - dm0))
C     Stress (global frame): s33 = tn, s13 = ts1, s23 = ts2; in plane
C       s11 = EIP (F11-1), s22 = EIP (F22-1), s12 = EIP/2 (F12+F21).
C     Viscous regularization: DV = (VISC DV_old + DTIME D)/(VISC+DTIME).
C
C     Output frame: global (Abaqus); corotated R^T s R for CalculiX
C     (-DCCX_COROT), R from the polar decomposition F = R U.
C     DDSDDE: small-strain tangent, ds_i/d(eps_j) = T0 dt_i/d(delta_j)
C     for the traction rows, consistent at fixed mode mix (unsymmetric
C     while the damage grows); rotated like the stress for CalculiX.
C     Voigt order 11, 22, 33, 12, 13, 23 (engineering shear strains).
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
      DIMENSION STRESS(NTENS),STATEV(NSTATV),
     1 DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2 STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3 PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3),
     4 JSTEP(4)
      DIMENSION DL(3), TR(3), TK(3), DT(3,3), SG(6), CG(6,6),
     1 IR(3)
#ifdef CCX_COROT
      DIMENSION CC(3,3), UU(3,3), UI(3,3), RR(3,3), TQ(6,6), WK(6,6),
     1 SM(3,3), SR(3,3)
      INTEGER IV(6), JV(6)
      DATA IV /1,2,3,1,1,2/, JV /1,2,3,2,3,3/
#endif
      DATA IR /3,5,6/
C
      T0 = PROPS(1)
      XKN = PROPS(2)
      XKS = PROPS(3)
      TN = PROPS(4)
      TS = PROPS(5)
      GIC = PROPS(6)
      GIIC = PROPS(7)
      ETA = PROPS(8)
      EIP = PROPS(9)
      VISC = PROPS(10)
C
C     Separations and the damage the current separation asks for
      DL(1) = T0*(DFGRD1(3,3) - 1.D0)
      DL(2) = T0*DFGRD1(1,3)
      DL(3) = T0*DFGRD1(2,3)
      DN = MAX(DL(1), 0.D0)
      DS2 = DL(2)**2 + DL(3)**2
      DM = SQRT(DN**2 + DS2)
      DTRY = 0.D0
      DDDM = 0.D0
      B = 0.D0
      IF (DM .GT. 0.D0) THEN
        Q = (XKN*DN/TN)**2 + XKS**2*DS2/TS**2
        B = XKS*DS2/(XKN*DN**2 + XKS*DS2)
        DM0 = DM/SQRT(Q)
        TEFF0 = DM0/DM*SQRT((XKN*DN)**2 + XKS**2*DS2)
        GC = GIC
        IF (B .GT. 0.D0) GC = GIC + (GIIC - GIC)*B**ETA
        DMF = 2.D0*GC/TEFF0
        IF (DM .GE. DMF) THEN
          DTRY = 1.D0
        ELSE IF (DM .GT. DM0) THEN
          DTRY = DMF*(DM - DM0)/(DM*(DMF - DM0))
          DDDM = DMF*DM0/(DM**2*(DMF - DM0))
        END IF
        STATEV(3) = MAX(STATEV(3), Q)
      END IF
      STATEV(4) = B
C
C     Irreversibility and viscous regularization
      DOLD = STATEV(1)
      IF (DTRY .GT. DOLD) THEN
        D = DTRY
      ELSE
        D = DOLD
        DDDM = 0.D0
      END IF
      W = 1.D0
      IF (VISC .GT. 0.D0 .AND. DTIME .GT. 0.D0) W = DTIME/(VISC+DTIME)
      DV = STATEV(2) + W*(D - STATEV(2))
      IF (VISC .LE. 0.D0 .OR. DTIME .LE. 0.D0) DV = D
      STATEV(1) = D
      STATEV(2) = DV
C
C     Tractions and their tangent dt_i/d(delta_j)
      TK(1) = XKN*DN
      TK(2) = XKS*DL(2)
      TK(3) = XKS*DL(3)
      IF (DL(1) .GT. 0.D0) THEN
        TR(1) = (1.D0 - DV)*XKN*DL(1)
      ELSE
        TR(1) = XKN*DL(1)
      END IF
      TR(2) = (1.D0 - DV)*XKS*DL(2)
      TR(3) = (1.D0 - DV)*XKS*DL(3)
      DO I = 1, 3
        DO J = 1, 3
          DT(I,J) = 0.D0
        END DO
      END DO
      DT(1,1) = (1.D0 - DV)*XKN
      IF (DL(1) .LE. 0.D0) DT(1,1) = XKN
      DT(2,2) = (1.D0 - DV)*XKS
      DT(3,3) = (1.D0 - DV)*XKS
      IF (DDDM .GT. 0.D0) THEN
        DO I = 1, 3
          DO J = 1, 3
            DMJ = DL(J)/DM
            IF (J .EQ. 1) DMJ = DN/DM
            DT(I,J) = DT(I,J) - W*TK(I)*DDDM*DMJ
          END DO
        END DO
      END IF
C
C     Global stress and small-strain tangent
      DO I = 1, 6
        SG(I) = 0.D0
        DO J = 1, 6
          CG(I,J) = 0.D0
        END DO
      END DO
      SG(1) = EIP*(DFGRD1(1,1) - 1.D0)
      SG(2) = EIP*(DFGRD1(2,2) - 1.D0)
      SG(4) = 0.5D0*EIP*(DFGRD1(1,2) + DFGRD1(2,1))
      SG(3) = TR(1)
      SG(5) = TR(2)
      SG(6) = TR(3)
      CG(1,1) = EIP
      CG(2,2) = EIP
      CG(4,4) = 0.5D0*EIP
      DO I = 1, 3
        DO J = 1, 3
          CG(IR(I),IR(J)) = T0*DT(I,J)
        END DO
      END DO
C
#ifdef CCX_COROT
C     Corotated frame: R = F U^-1; stress R^T s R, tangent rotated
C     with the same 6x6 stress transformation
      DO I = 1, 3
        DO J = 1, 3
          SUM = 0.D0
          DO K = 1, 3
            SUM = SUM + DFGRD1(K,I)*DFGRD1(K,J)
          END DO
          CC(I,J) = SUM
        END DO
      END DO
      CALL CSQRT33(CC, UU)
      CALL CINV33(UU, UI, DETU)
      DO I = 1, 3
        DO J = 1, 3
          SUM = 0.D0
          DO K = 1, 3
            SUM = SUM + DFGRD1(I,K)*UI(K,J)
          END DO
          RR(I,J) = SUM
        END DO
      END DO
C     TQ(a,b): corotated Voigt component a of R^T E_b R, E_b the
C     global unit (symmetric) basis tensor of Voigt component b
      DO NB = 1, 6
        DO I = 1, 3
          DO J = 1, 3
            SM(I,J) = 0.D0
          END DO
        END DO
        SM(IV(NB),JV(NB)) = 1.D0
        SM(JV(NB),IV(NB)) = 1.D0
        DO I = 1, 3
          DO J = 1, 3
            SUM = 0.D0
            DO K = 1, 3
              DO L = 1, 3
                SUM = SUM + RR(K,I)*SM(K,L)*RR(L,J)
              END DO
            END DO
            SR(I,J) = SUM
          END DO
        END DO
        DO NA = 1, 6
          TQ(NA,NB) = SR(IV(NA),JV(NA))
        END DO
      END DO
      DO I = 1, NTENS
        SUM = 0.D0
        DO K = 1, 6
          SUM = SUM + TQ(I,K)*SG(K)
        END DO
        STRESS(I) = SUM
      END DO
C     corotated tangent: TQ CG TQ^T (engineering shear in the columns)
      DO I = 1, 6
        DO J = 1, 6
          SUM = 0.D0
          DO K = 1, 6
            SUM = SUM + CG(I,K)*TQ(J,K)
          END DO
          WK(I,J) = SUM
        END DO
      END DO
      DO I = 1, NTENS
        DO J = 1, NTENS
          SUM = 0.D0
          DO K = 1, 6
            SUM = SUM + TQ(I,K)*WK(K,J)
          END DO
          DDSDDE(I,J) = SUM
        END DO
      END DO
#else
      DO I = 1, NTENS
        STRESS(I) = SG(I)
        DO J = 1, NTENS
          DDSDDE(I,J) = CG(I,J)
        END DO
      END DO
#endif
      RETURN
      END
C
#ifdef CCX_COROT
C-----------------------------------------------------------------------
C     Inverse of a 3x3 matrix
C-----------------------------------------------------------------------
      SUBROUTINE CINV33(A, AINV, DETA)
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
      SUBROUTINE CSQRT33(C, U)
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
#endif
