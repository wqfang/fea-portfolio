C=======================================================================
C     UMAT: incremental (hypoelastic) thermoelasticity, small strain
C
C     Isotropic, with temperature-dependent modulus E(T) and tangent
C     expansion coefficient alpha(T); Poisson's ratio constant:
C
C       d(sigma) = C(T) : (d(eps) - alpha(T) dT I)
C
C     unlike the total form of *ELASTIC with temperature-dependent
C     data in CalculiX and Abaqus, sigma = C(T) : (eps - eps_th(T)),
C     which loads all of the thermal strain since the stress-free
C     temperature at the current modulus. For a mold compound cooled
C     through its glass transition the two differ in sign (Project 5).
C
C     Within an increment the strain is taken linear in temperature:
C       d(sigma) = Cbar : d(eps) - Int C(T) alpha(T) dT I
C       Cbar     = (1 / dT) Int C(T) dT          (DDSDDE)
C     both integrals by Simpson's rule on NSUB sub-intervals.
C
C     PROPS(1)    NU   Poisson's ratio
C     PROPS(2)    T0   initial (stress-free) temperature
C     PROPS(3)    N    number of table points (2 to 20)
C     PROPS(4..)  N triples  T_k, E_k, ALPHA_k (tangent), T ascending;
C                 linear in between, constant beyond the ends
C     STATEV(1)   temperature at the end of the last increment
C     STATEV(2)   1 once initialized
C     STATEV(3:8) stress at the end of the last increment
C
C     Temperatures: Abaqus passes TEMP at the start of the increment
C     and the increment DTEMP; CalculiX passes TEMP at the end and
C     DTEMP = 0. Either way TEMP + DTEMP is the end temperature, and
C     the start is taken from STATEV(1). No *EXPANSION in the deck:
C     STRAN, DSTRAN are then the total strains.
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
C
      PARAMETER (NSUB=20)
      DOUBLE PRECISION XNU,T0,TA,TB,H,T,W,E,A,SE,SEA,EBAR,EAINT,
     1 F1,F2,G,DS(6)
      INTEGER N,K,I,J
C
      XNU = PROPS(1)
      T0 = PROPS(2)
      N = NINT(PROPS(3))
      IF (STATEV(2) .LT. 0.5D0) THEN
         STATEV(1) = T0
         STATEV(2) = 1.D0
         DO I = 1, 6
            STATEV(2+I) = 0.D0
         END DO
      END IF
      TA = STATEV(1)
      TB = TEMP + DTEMP
C
C     integrals of E and E*alpha over [TA, TB] (Simpson, NSUB even)
      SE = 0.D0
      SEA = 0.D0
      H = (TB - TA) / NSUB
      DO K = 0, NSUB
         T = TA + K * H
         IF (K .EQ. 0 .OR. K .EQ. NSUB) THEN
            W = 1.D0
         ELSE IF (MOD(K, 2) .EQ. 1) THEN
            W = 4.D0
         ELSE
            W = 2.D0
         END IF
         CALL TPROP(T, PROPS, N, E, A)
         SE = SE + W * E
         SEA = SEA + W * E * A
      END DO
      SE = SE * H / 3.D0
      SEA = SEA * H / 3.D0
      IF (ABS(TB - TA) .GT. 1.D-12) THEN
         EBAR = SE / (TB - TA)
      ELSE
         CALL TPROP(TB, PROPS, N, EBAR, A)
      END IF
      EAINT = SEA
C
C     isotropic stiffness with EBAR; the thermal part acts on the
C     normal stresses through the bulk factor E/(1 - 2 nu)
      F1 = EBAR * (1.D0 - XNU) / ((1.D0 + XNU) * (1.D0 - 2.D0 * XNU))
      F2 = EBAR * XNU / ((1.D0 + XNU) * (1.D0 - 2.D0 * XNU))
      G = EBAR / (2.D0 * (1.D0 + XNU))
      DO I = 1, NTENS
         DO J = 1, NTENS
            DDSDDE(I, J) = 0.D0
         END DO
      END DO
      DO I = 1, NDI
         DO J = 1, NDI
            DDSDDE(I, J) = F2
         END DO
         DDSDDE(I, I) = F1
      END DO
      DO I = NDI + 1, NTENS
         DDSDDE(I, I) = G
      END DO
C
      DO I = 1, NTENS
         DS(I) = 0.D0
         DO J = 1, NTENS
            DS(I) = DS(I) + DDSDDE(I, J) * DSTRAN(J)
         END DO
      END DO
      DO I = 1, NDI
         DS(I) = DS(I) - EAINT / (1.D0 - 2.D0 * XNU)
      END DO
      DO I = 1, NTENS
         STRESS(I) = STATEV(2+I) + DS(I)
         STATEV(2+I) = STRESS(I)
      END DO
      STATEV(1) = TB
      RETURN
      END
C
C-----------------------------------------------------------------------
      SUBROUTINE TPROP(T, PROPS, N, E, A)
C     E(T) and alpha(T): linear in the table, constant beyond its ends
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION PROPS(*)
      DOUBLE PRECISION T, E, A, S
      INTEGER N, K, I0
      I0 = 3
      IF (T .LE. PROPS(I0+1)) THEN
         E = PROPS(I0+2)
         A = PROPS(I0+3)
         RETURN
      END IF
      IF (T .GE. PROPS(I0+3*(N-1)+1)) THEN
         E = PROPS(I0+3*(N-1)+2)
         A = PROPS(I0+3*(N-1)+3)
         RETURN
      END IF
      DO K = 1, N - 1
         IF (T .LE. PROPS(I0+3*K+1)) THEN
            S = (T - PROPS(I0+3*(K-1)+1))
     1        / (PROPS(I0+3*K+1) - PROPS(I0+3*(K-1)+1))
            E = PROPS(I0+3*(K-1)+2)
     1        + S * (PROPS(I0+3*K+2) - PROPS(I0+3*(K-1)+2))
            A = PROPS(I0+3*(K-1)+3)
     1        + S * (PROPS(I0+3*K+3) - PROPS(I0+3*(K-1)+3))
            RETURN
         END IF
      END DO
      RETURN
      END
