C
C=======================================================================
C
      SUBROUTINE EIG_SWEEP_MATRIX(JE,N,SM,LDS,BETA,SHIFT,GATOMS,NG,
     &                            INFO)
C
C   Iteration matrix of the outward domain sweep, built from the
C     kernel matrix K = G0 T that EIG_MAT_MS has just stored in SM.
C     Its eigenvalues are what the sweep does to the series
C     (the series itself has the eigenvalues of K).
C
C     The atoms are split into outward groups with the same geometric
C     rule as MS_SWEEP_GRP (atom 1 is the absorber, GATOMS<=0 selects
C     MIN(32,MAX(8,(NAT+2)/3))).  With A = I - K ordered group by group,
C     D = block diagonal part, L = strictly block lower part:
C         P = D/BETA + L ,    M = I - P^-1 A .
C     One sweep is X <- M X + P^-1 B  (block SOR, multiplicative
C     Schwarz without overlap, X_G <- X_G + BETA A_GG^-1 (B_G-(AX)_G)).
C     P^-1 A is formed block row by block row,
C         C_i = BETA D_i^-1 ( A_i: - sum_{j<i} A_ij C_j ),
C     with one LU factor per group.  On return SM(1:N,1:N) holds M with
C     the unknowns in group order (the eigenvalues do not depend on
C     the order).  NG is the number of groups.  INFO=0 on success.
C     SHIFT<>0 applies the real-axis recentring of MS_SWEEP_GRP,
C         M <- (M - SHIFT I) / (1 - SHIFT) ,
C     which has the same fixed point and maps eig(M) to (lambda-SHIFT)/(1-SHIFT).
C
      USE DIM_MOD
      USE COOR_MOD
      USE TRANS_MOD
C
      INTEGER JE,N,LDS,GATOMS,NG,INFO
      REAL*8 BETA,SHIFT
      COMPLEX*16 SM(LDS,*)
C
      COMPLEX*16, ALLOCATABLE :: AP(:,:),T(:,:),DF(:,:)
      INTEGER, ALLOCATABLE :: AQ(:),ABASE(:),ASSIGNED(:),GMEM(:)
      INTEGER, ALLOCATABLE :: GSTART(:),GDIM(:),PERM(:),GOFF(:),IPIV(:)
      REAL*8, ALLOCATABLE :: AXYZ(:,:),D0(:),SCORE(:)
      INTEGER NAT,JT,JN,LMJ,IA,IG,G,I0,JATL,ISEED,INEXT,NMEM,NLEFT
      INTEGER ITMP,JJ,MAXM,M,S,E,IR,IC,K,INFO2,NPOS
      REAL*8 DX,DY,DZ,BEST,DMIN
      COMPLEX*16 ONEC,ZEROC
C
      INFO=0
      ONEC=(1.D0,0.D0)
      ZEROC=(0.D0,0.D0)
      NAT=0
      DO JT=1,N_PROT
        NAT=NAT+NATYP(JT)
      ENDDO
      ALLOCATE(AQ(NAT),ABASE(NAT),AXYZ(3,NAT))
      IA=0
      I0=0
      DO JT=1,N_PROT
        LMJ=LMAX(JT,JE)
        DO JN=1,NATYP(JT)
          IA=IA+1
          AQ(IA)=(LMJ+1)*(LMJ+1)
          ABASE(IA)=I0
          I0=I0+AQ(IA)
          JATL=NCORR(JN,JT)
          AXYZ(1,IA)=DBLE(SYM_AT(1,JATL))
          AXYZ(2,IA)=DBLE(SYM_AT(2,JATL))
          AXYZ(3,IA)=DBLE(SYM_AT(3,JATL))
        ENDDO
      ENDDO
      IF(I0.NE.N) THEN
        INFO=-1
        DEALLOCATE(AQ,ABASE,AXYZ)
        RETURN
      ENDIF
      G=GATOMS
      IF(G.LE.0) G=MIN(32,MAX(8,(NAT+2)/3))
      G=MAX(1,G)
C
C     ---- groups: outward, geometry only (as in MS_SWEEP_GRP) ----
      ALLOCATE(D0(NAT),SCORE(NAT),ASSIGNED(NAT),GMEM(NAT),
     1         GSTART(NAT+1))
      CALL MS_SWEEP_GROUPS(NAT,AXYZ,G,NG,GMEM,GSTART)
C
C     ---- permutation to group order, group sizes ----
      ALLOCATE(GDIM(NG),GOFF(NG+1),PERM(N))
      NPOS=0
      MAXM=0
      GOFF(1)=1
      DO IG=1,NG
        M=0
        DO IA=GSTART(IG),GSTART(IG+1)-1
          DO IR=1,AQ(GMEM(IA))
            NPOS=NPOS+1
            PERM(NPOS)=ABASE(GMEM(IA))+IR
          ENDDO
          M=M+AQ(GMEM(IA))
        ENDDO
        GDIM(IG)=M
        MAXM=MAX(MAXM,M)
        GOFF(IG+1)=GOFF(IG)+M
      ENDDO
C
C     ---- A = I - K in group order ----
      ALLOCATE(AP(N,N),T(MAXM,N),DF(MAXM,MAXM),IPIV(MAXM))
      DO IC=1,N
        DO IR=1,N
          AP(IR,IC)=-SM(PERM(IR),PERM(IC))
        ENDDO
        AP(IC,IC)=AP(IC,IC)+ONEC
      ENDDO
C
C     ---- C = P^-1 A, block row by block row (stored over A) ----
      DO IG=1,NG
        M=GDIM(IG)
        S=GOFF(IG)
        E=S+M-1
        DF(1:M,1:M)=AP(S:E,S:E)
        CALL ZGETRF(M,M,DF,MAXM,IPIV,INFO2)
        IF(INFO2.NE.0) THEN
          INFO=-2
          EXIT
        ENDIF
        T(1:M,1:N)=AP(S:E,1:N)
        IF(S.GT.1) THEN
          CALL ZGEMM('N','N',M,N,S-1,-ONEC,AP(S,1),N,AP(1,1),N,
     1               ONEC,T,MAXM)
        ENDIF
        CALL ZGETRS('N',M,N,DF,MAXM,IPIV,T,MAXM,INFO2)
        AP(S:E,1:N)=BETA*T(1:M,1:N)
      ENDDO
C
C     ---- M = I - C, returned in SM ----
      IF(INFO.EQ.0) THEN
        DO IC=1,N
          DO IR=1,N
            SM(IR,IC)=-AP(IR,IC)
          ENDDO
          SM(IC,IC)=SM(IC,IC)+ONEC
        ENDDO
C       real-axis recentring: M <- (M - SHIFT I) / (1 - SHIFT)
        IF(SHIFT.NE.0.D0) THEN
          DO IC=1,N
            DO IR=1,N
              SM(IR,IC)=SM(IR,IC)/(1.D0-SHIFT)
            ENDDO
            SM(IC,IC)=SM(IC,IC)-SHIFT/(1.D0-SHIFT)
          ENDDO
        ENDIF
      ENDIF
      DEALLOCATE(AP,T,DF,IPIV,GDIM,GOFF,PERM,AQ,ABASE,AXYZ,D0,SCORE,
     1           ASSIGNED,GMEM,GSTART)
      RETURN
      END
