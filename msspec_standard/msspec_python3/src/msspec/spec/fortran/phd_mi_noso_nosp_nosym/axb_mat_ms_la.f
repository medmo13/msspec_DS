      MODULE MS_SWEEP_MOD
C     Target-atom restriction for the streamed action (sweep series).
C     SW_LO=0 and no mask: all atoms.  SW_LO>=1: atoms SW_LO..SW_HI.
C     SW_MASK allocated: only atoms with SW_MASK(atom)=1.
      INTEGER :: SW_LO=0,SW_HI=0
      INTEGER, ALLOCATABLE :: SW_MASK(:)
      END MODULE MS_SWEEP_MOD
C
C=======================================================================
C
      SUBROUTINE MS_SWEEP_GRP(JE,N,NRHS,B,LDB,ORDER,BETA,GATOMS,
     1                        RESTOL,MAXORD,VERBOSE,SHIFT,INFO)
C
C   Outward domain-sweep series for (I-G0T) X = B (matrix-free).
C     The atoms are split into groups of at most GATOMS atoms, built
C     from geometry only: each group starts at the unassigned atom
C     nearest to the absorber (atom 1) and grows by the atom with the
C     largest sum of 1/r to the current members.  The groups are
C     therefore ordered outward from the absorber.  The multiple
C     scattering inside each group is solved exactly (one LU factor per
C     group, assembled once from the exact pair blocks); the groups are
C     updated one after another with the latest X (multiplicative
C     Schwarz without overlap):
C         X_G <- X_G + BETA * A_GG^-1 ( B_G - (A X)_G ).
C     The rows (A X)_G come from the streamed action restricted to the
C     atoms of G, so one order costs one pass over the operator.
C     GATOMS<=0 selects MIN(32,MAX(8,(NAT+2)/3)).
C     Safety net (RESTOL>0): after ORDER orders the true relative
C     residual is checked; more orders are added until it is <= RESTOL
C     (at most MAXORD).  If the update grows, the residual stagnates or
C     blows up, or MAXORD is reached, INFO=1 is returned with B
C     untouched so the caller can fall back to dense LU.  RESTOL<=0
C     disables the check: exactly ORDER orders are run.
C     LDB must equal LINMAX*NATCLU_M.  B is overwritten by X.
C     SHIFT<>0 (real-axis recentring): after each order the iterate is
C         X <- X_old + (X_sweep - X_old) / (1 - SHIFT),
C     which moves the spectrum of the iteration matrix by -SHIFT and
C     rescales it by 1/(1-SHIFT); the fixed point is unchanged.  This
C     needs one extra copy of X (XOLD), allocated only when SHIFT<>0.
C     Enabled by MSSPEC_TEST_SWEEP_SERIES=3.
C     MSSPEC_SWEEP_OVERLAP=m (default 0): each group also takes the m
C     outside atoms with the largest sum of 1/r to its members
C     (MS_SWEEP_EXTEND); the whole extended group is solved and updated
C     (multiplicative Schwarz with overlap).
C     MSSPEC_SWEEP_ADAPT=1 (default 0): adaptive relaxation of the whole
C     pass, one real factor per right-hand side, with no extra operator
C     pass (vector Aitken rule).  With d_k = X_sweep - X_old:
C         a_1 = 1,  a_k = -a_(k-1) Re<d_(k-1),d_k-d_(k-1)>
C                          / ||d_k-d_(k-1)||**2 ,
C         X <- X_old + a_k d_k .
C     It replaces SHIFT and needs two extra solution-sized arrays.
C     BETA<=0 selects 0.8 or 1.0 by a power estimate of rho(M)
C     (MS_SWEEP_RHO, 6 passes each); the smaller estimate wins.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      USE MS_SWEEP_MOD
C
      INTEGER JE,N,NRHS,LDB,ORDER,GATOMS,MAXORD,VERBOSE,INFO
      REAL*8 BETA,RESTOL,SHIFT
      COMPLEX*16 B(LDB,*)
C
      COMPLEX*16, ALLOCATABLE :: X(:,:),Y(:,:),RG(:,:),BLK(:,:),
     &                           XOLD(:,:)
      COMPLEX*16, ALLOCATABLE :: LUF(:)
      INTEGER, ALLOCATABLE :: ATYP(:),ANUM(:),ABASE(:),AQ(:)
      INTEGER, ALLOCATABLE :: GMEM(:),GSTART(:),GDIM(:),LUPOS(:)
      INTEGER, ALLOCATABLE :: IPOS(:),IPIV(:),ASSIGNED(:)
      REAL*8, ALLOCATABLE :: AXYZ(:,:),D0(:),SCORE(:)
      INTEGER NAT,JT,JN,LMJ,IT,IA,IG,NG,G,M,I0,ROW,KA,LA,IBLK,JBLK
      INTEGER ISEED,INEXT,NMEM,NLEFT,MAXM,JATL,IR,IC2,KR,KC,TOTAL
      INTEGER ITMP,JJ,ILU,INFO2
      REAL*8 DX,DY,DZ,R,BEST,DMIN,RES,RESB,RN,BN
      REAL*8 BNORM,UPD,UPD1,RESPREV
      REAL*8 BTW,RH8,RH10,RHMIN
      LOGICAL BAD
      COMPLEX*16 ONEC,ZEROC
      INTEGER NOV,IADAPT,LENV,ISTAT,NEXTM,IDEV
      CHARACTER*16 CENV
      INTEGER, ALLOCATABLE :: EMEM(:),ESTART(:)
      COMPLEX*16, ALLOCATABLE :: DPREV(:,:)
      REAL*8, ALLOCATABLE :: ACOEF(:)
      REAL*8 ANUM_RE,ADEN
      COMPLEX*16 DNEW,DDIF
C
      INFO=0
      NOV=0
      CENV=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_OVERLAP',CENV,
     1     LENGTH=LENV,STATUS=ISTAT)
      IF(ISTAT.EQ.0.AND.LENV.GT.0) READ(CENV,*,IOSTAT=ISTAT) NOV
      NOV=MAX(0,NOV)
      IADAPT=0
      CENV=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_ADAPT',CENV,
     1     LENGTH=LENV,STATUS=ISTAT)
      IF(ISTAT.EQ.0.AND.LENV.GT.0) THEN
        IF(CENV(1:1).EQ.'1') IADAPT=1
      ENDIF
      ONEC=(1.D0,0.D0)
      ZEROC=(0.D0,0.D0)
      NAT=0
      DO JT=1,N_PROT
        NAT=NAT+NATYP(JT)
      ENDDO
      ALLOCATE(ATYP(NAT),ANUM(NAT),ABASE(NAT),AQ(NAT),AXYZ(3,NAT))
      IA=0
      I0=0
      DO JT=1,N_PROT
        LMJ=LMAX(JT,JE)
        DO JN=1,NATYP(JT)
          IA=IA+1
          ATYP(IA)=JT
          ANUM(IA)=JN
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
        DEALLOCATE(ATYP,ANUM,ABASE,AQ,AXYZ)
        RETURN
      ENDIF
      G=GATOMS
      IF(G.LE.0) G=MIN(32,MAX(8,(NAT+2)/3))
      G=MAX(1,G)
C
C     ---- groups: outward, geometry only ----
      ALLOCATE(D0(NAT),SCORE(NAT),ASSIGNED(NAT),GMEM(NAT),
     1         GSTART(NAT+1))
      CALL MS_SWEEP_GROUPS(NAT,AXYZ,G,NG,GMEM,GSTART)
C     ---- optional overlap: replace the member lists by the extended ones
      IF(NOV.GT.0) THEN
        NEXTM=0
        DO IG=1,NG
          NEXTM=NEXTM+MIN(NAT,GSTART(IG+1)-GSTART(IG)+NOV)
        ENDDO
        ALLOCATE(EMEM(NEXTM),ESTART(NG+1))
        CALL MS_SWEEP_EXTEND(NAT,AXYZ,NOV,NG,GMEM,GSTART,EMEM,ESTART)
        CALL MOVE_ALLOC(EMEM,GMEM)
        CALL MOVE_ALLOC(ESTART,GSTART)
        WRITE(6,*) 'MSSPEC_SWEEP_OVERLAP atoms per group =',NOV
      ENDIF
C
      IF(VERBOSE.EQ.1) THEN
        WRITE(6,*) 'MSSPEC_SWEEP_EMITTER',(AXYZ(IA,1),IA=1,3)
        DO IG=1,NG
          WRITE(6,*) 'MSSPEC_SWEEP_MEMBERS',IG,
     1               (GMEM(IA),IA=GSTART(IG),GSTART(IG+1)-1)
        ENDDO
      ENDIF
C
C     ---- optional external back end (same domains, same pass) ----
C     MSSPEC_SWEEP_DEVICE=gpu or cpu_stored; unset or cpu: below.
      CENV=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_DEVICE',CENV,
     1     STATUS=ISTAT)
      IF(ISTAT.EQ.0.AND.(CENV.EQ.'gpu'.OR.CENV.EQ.'cpu_stored')) THEN
        IF(SHIFT.NE.0.D0.OR.IADAPT.EQ.1.OR.BETA.LE.0.D0) THEN
          WRITE(6,*) 'MSSPEC_SWEEP_DEVICE: shift, adaptive and auto ',
     1               'beta are not supported'
          STOP 95
        ENDIF
        IDEV=0
        IF(CENV.EQ.'gpu') IDEV=1
        WRITE(6,*) 'MSSPEC_SWEEP_GRP atoms,group size,groups =',
     1             NAT,G,NG
        CALL MS_SWEEP_EXT(JE,N,NRHS,B,LDB,ORDER,BETA,RESTOL,MAXORD,
     1                    NAT,ATYP,ABASE,AQ,NG,GMEM,GSTART,
     2                    GSTART(NG+1)-1,IDEV,INFO)
        DEALLOCATE(ATYP,ANUM,ABASE,AQ,AXYZ,D0,SCORE,ASSIGNED,GMEM,
     1             GSTART)
        RETURN
      ENDIF
C
C     ---- local exact factors: one dense block per group ----
      ALLOCATE(GDIM(NG),LUPOS(NG+1),IPOS(NG+1))
      TOTAL=0
      MAXM=0
      LUPOS(1)=1
      IPOS(1)=1
      DO IG=1,NG
        M=0
        DO IA=GSTART(IG),GSTART(IG+1)-1
          M=M+AQ(GMEM(IA))
        ENDDO
        GDIM(IG)=M
        MAXM=MAX(MAXM,M)
        LUPOS(IG+1)=LUPOS(IG)+M*M
        IPOS(IG+1)=IPOS(IG)+M
      ENDDO
      ALLOCATE(LUF(LUPOS(NG+1)),IPIV(IPOS(NG+1)))
      ALLOCATE(BLK(LINMAX,LINMAX))
      LUF=ZEROC
      DO IG=1,NG
        M=GDIM(IG)
        ILU=LUPOS(IG)
        ROW=0
        DO KA=GSTART(IG),GSTART(IG+1)-1
          IBLK=GMEM(KA)
          KC=0
          DO LA=GSTART(IG),GSTART(IG+1)-1
            JBLK=GMEM(LA)
            IF(IBLK.EQ.JBLK) THEN
              DO IR=1,AQ(IBLK)
                LUF(ILU+(KC+IR-1)*M+ROW+IR-1)=ONEC
              ENDDO
            ELSE
              CALL MS_TREE_PAIR_BLOCK(JE,ATYP(IBLK),ANUM(IBLK),
     1                                ATYP(JBLK),ANUM(JBLK),BLK)
              DO IC2=1,AQ(JBLK)
                DO IR=1,AQ(IBLK)
                  LUF(ILU+(KC+IC2-1)*M+ROW+IR-1)=BLK(IR,IC2)
                ENDDO
              ENDDO
            ENDIF
            KC=KC+AQ(JBLK)
          ENDDO
          ROW=ROW+AQ(IBLK)
        ENDDO
        CALL ZGETRF(M,M,LUF(ILU),M,IPIV(IPOS(IG)),INFO2)
        IF(INFO2.NE.0) THEN
          WRITE(6,*) 'MS_SWEEP_GRP: singular group block, info =',
     1               INFO2,' group',IG
          INFO=-2
        ENDIF
      ENDDO
      DEALLOCATE(BLK)
      WRITE(6,*) 'MSSPEC_SWEEP_GRP atoms,group size,groups,max local,',
     1           'factor MiB =',NAT,G,NG,MAXM,
     2           16.D0*DBLE(LUPOS(NG+1)-1)/1048576.D0
      IF(INFO.NE.0) THEN
        DEALLOCATE(ATYP,ANUM,ABASE,AQ,AXYZ,D0,SCORE,ASSIGNED,GMEM,
     1             GSTART,GDIM,LUPOS,IPOS,LUF,IPIV)
        RETURN
      ENDIF
C
C     ---- sweeps ----
      ALLOCATE(X(LDB,NRHS),Y(LDB,NRHS),RG(MAXM,NRHS))
      X=ZEROC
      Y=ZEROC
      BNORM=0.D0
      DO IC2=1,NRHS
        DO IR=1,N
          BNORM=BNORM+ABS(B(IR,IC2))**2
        ENDDO
      ENDDO
      BNORM=DSQRT(BNORM)
      ALLOCATE(SW_MASK(NAT))
      SW_MASK=0
      SW_LO=0
      SW_HI=0
      IT=0
      RESPREV=1.D300
      UPD1=0.D0
      INFO=0
      IF(SHIFT.NE.0.D0.OR.IADAPT.EQ.1) ALLOCATE(XOLD(LDB,NRHS))
      IF(IADAPT.EQ.1) THEN
        ALLOCATE(DPREV(LDB,NRHS),ACOEF(NRHS))
        ACOEF=1.D0
        WRITE(6,*) 'MSSPEC_SWEEP_ADAPT adaptive relaxation of the pass'
      ENDIF
      BTW=BETA
      IF(BETA.LE.0.D0) THEN
C       automatic relaxation: the smaller estimated rho(M) wins
        CALL MS_SWEEP_RHO(JE,N,LDB,NG,GMEM,GSTART,GDIM,AQ,ABASE,
     1                    LUPOS,IPOS,LUF,IPIV,MAXM,0.8D0,6,SHIFT,RH8)
        CALL MS_SWEEP_RHO(JE,N,LDB,NG,GMEM,GSTART,GDIM,AQ,ABASE,
     1                    LUPOS,IPOS,LUF,IPIV,MAXM,1.D0,6,SHIFT,RH10)
        BTW=0.8D0
        IF(RH10.LT.MIN(RH8,1.D0)) BTW=1.D0
        WRITE(6,*) 'MSSPEC_SWEEP_AUTO rho(0.8),rho(1.0),beta =',
     1             RH8,RH10,BTW
        RHMIN=MIN(RH8,RH10)
        IF(RHMIN.GE.1.D0) WRITE(6,*)
     1     'MSSPEC_SWEEP_AUTO warning: no beta gives rho(M)<1'
        IF((RHMIN.GT.0.D0).AND.(RHMIN.LT.1.D0)) WRITE(6,*)
     1     'MSSPEC_SWEEP_AUTO predicted order for 3%:',
     2     DLOG(0.03D0)/DLOG(RHMIN)
      ENDIF
      DO
        IT=IT+1
        UPD=0.D0
        IF(SHIFT.NE.0.D0.OR.IADAPT.EQ.1) XOLD=X
        DO IG=1,NG
          M=GDIM(IG)
          DO IA=GSTART(IG),GSTART(IG+1)-1
            SW_MASK(GMEM(IA))=1
          ENDDO
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,Y)
          ROW=0
          DO IA=GSTART(IG),GSTART(IG+1)-1
            IBLK=GMEM(IA)
            DO IR=1,AQ(IBLK)
              RG(ROW+IR,1:NRHS)=B(ABASE(IBLK)+IR,1:NRHS)
     1                         -Y(ABASE(IBLK)+IR,1:NRHS)
            ENDDO
            ROW=ROW+AQ(IBLK)
          ENDDO
          CALL ZGETRS('N',M,NRHS,LUF(LUPOS(IG)),M,IPIV(IPOS(IG)),
     1                RG,MAXM,INFO2)
          ROW=0
          DO IA=GSTART(IG),GSTART(IG+1)-1
            IBLK=GMEM(IA)
            DO IR=1,AQ(IBLK)
              X(ABASE(IBLK)+IR,1:NRHS)=X(ABASE(IBLK)+IR,1:NRHS)
     1                                +BTW*RG(ROW+IR,1:NRHS)
              UPD=UPD+BTW*BTW*SUM(ABS(RG(ROW+IR,1:NRHS))**2)
            ENDDO
            ROW=ROW+AQ(IBLK)
          ENDDO
          DO IA=GSTART(IG),GSTART(IG+1)-1
            SW_MASK(GMEM(IA))=0
          ENDDO
        ENDDO
C       adaptive relaxation of the whole pass (same fixed point)
        IF(IADAPT.EQ.1) THEN
          DO IC2=1,NRHS
            IF(IT.GT.1) THEN
              ANUM_RE=0.D0
              ADEN=0.D0
              DO IR=1,N
                DDIF=(X(IR,IC2)-XOLD(IR,IC2))-DPREV(IR,IC2)
                ANUM_RE=ANUM_RE+DBLE(DCONJG(DPREV(IR,IC2))*DDIF)
                ADEN=ADEN+DBLE(DDIF)**2+DIMAG(DDIF)**2
              ENDDO
              IF(ADEN.GT.0.D0) ACOEF(IC2)=-ACOEF(IC2)*ANUM_RE/ADEN
            ENDIF
            DO IR=1,N
              DNEW=X(IR,IC2)-XOLD(IR,IC2)
              DPREV(IR,IC2)=DNEW
              IF(IT.GT.1) X(IR,IC2)=XOLD(IR,IC2)+ACOEF(IC2)*DNEW
            ENDDO
          ENDDO
          IF(VERBOSE.EQ.1) WRITE(6,*) 'MSSPEC_SWEEP_ADAPT factors',IT,
     1                                ACOEF
C       real-axis recentring of the whole pass (same fixed point)
        ELSEIF(SHIFT.NE.0.D0) THEN
          X=XOLD+(X-XOLD)/(1.D0-SHIFT)
        ENDIF
        UPD=DSQRT(UPD)/MAX(BNORM,1.D-300)
        IF(IT.EQ.1) UPD1=UPD
C       free divergence guard: the update must not grow
        IF(RESTOL.GT.0.D0) THEN
          BAD=(UPD.NE.UPD).OR.(UPD.GT.10.D0*MAX(UPD1,1.D-300))
          IF(BAD) THEN
            WRITE(6,*) 'MSSPEC_SWEEP_GRP update grows at order',IT
            INFO=1
            EXIT
          ENDIF
        ENDIF
        IF((VERBOSE.EQ.1).OR.(IT.GE.ORDER)) THEN
          DEALLOCATE(SW_MASK)
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,Y)
          ALLOCATE(SW_MASK(NAT))
          SW_MASK=0
          RES=0.D0
          DO IC2=1,NRHS
            RN=0.D0
            BN=0.D0
            DO IR=1,N
              RN=RN+ABS(B(IR,IC2)-Y(IR,IC2))**2
              BN=BN+ABS(B(IR,IC2))**2
            ENDDO
            IF(BN.GT.0.D0) THEN
              RESB=DSQRT(RN/BN)
              IF(RESB.GT.RES) RES=RESB
              IF(RESB.NE.RESB) RES=1.D300
            ENDIF
          ENDDO
          WRITE(6,*) 'MSSPEC_SWEEP_GRP order,beta,max rel residual =',
     1               IT,BTW,RES
          IF(IT.GE.ORDER) THEN
            IF(RESTOL.LE.0.D0) EXIT
            IF(RES.LE.RESTOL) EXIT
            BAD=(RES.GT.10.D0).OR.(IT.GE.MAXORD)
            IF((IT.GT.ORDER).AND.(RES.GT.0.9D0*RESPREV)) BAD=.TRUE.
            IF(BAD) THEN
              WRITE(6,*) 'MSSPEC_SWEEP_GRP not converged: order,res =',
     1                   IT,RES
              INFO=1
              EXIT
            ENDIF
            RESPREV=RES
          ENDIF
        ENDIF
      ENDDO
      IF(ALLOCATED(SW_MASK)) DEALLOCATE(SW_MASK)
      SW_LO=0
      SW_HI=0
      IF(INFO.EQ.0) B(1:N,1:NRHS)=X(1:N,1:NRHS)
      IF(ALLOCATED(XOLD)) DEALLOCATE(XOLD)
      IF(ALLOCATED(DPREV)) DEALLOCATE(DPREV,ACOEF)
      DEALLOCATE(X,Y,RG,ATYP,ANUM,ABASE,AQ,AXYZ,D0,SCORE,ASSIGNED,GMEM,
     1           GSTART,GDIM,LUPOS,IPOS,LUF,IPIV)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE MS_SWEEP_RHO(JE,N,LDB,NG,GMEM,GSTART,GDIM,AQ,ABASE,
     1                        LUPOS,IPOS,LUF,IPIV,MAXM,BTW,NPASS,SHIFT,
     2                        RHO)
C
C   Power estimate of the spectral radius of the sweep iteration matrix
C   M = I - P^-1 A for relaxation BTW.  One column, B = 0, fixed start
C   vector, NPASS passes with the group factors of MS_SWEEP_GRP.
C   RHO = (||X_NPASS|| / ||X_NPASS-3||)**(1/3), the geometric mean of
C   the last three growth ratios (NPASS must be at least 4).
C   The module array SW_MASK must be allocated by the caller.
C   Same recentring as MS_SWEEP_GRP when SHIFT<>0.
C
      USE MS_SWEEP_MOD
C
      INTEGER JE,N,LDB,NG,MAXM,NPASS
      INTEGER GMEM(*),GSTART(*),GDIM(*),AQ(*),ABASE(*)
      INTEGER LUPOS(*),IPOS(*),IPIV(*)
      COMPLEX*16 LUF(*)
      REAL*8 BTW,SHIFT,RHO
C
      COMPLEX*16, ALLOCATABLE :: X(:,:),Y(:,:),RG(:,:),XOLD(:,:)
      REAL*8 NRM(0:NPASS)
      INTEGER IT,IG,IA,IBLK,IR,M,ROW,INFO2
      COMPLEX*16 ZEROC
C
      ZEROC=(0.D0,0.D0)
      ALLOCATE(X(LDB,1),Y(LDB,1),RG(MAXM,1))
      IF(SHIFT.NE.0.D0) ALLOCATE(XOLD(LDB,1))
      X=ZEROC
      Y=ZEROC
      DO IR=1,N
        X(IR,1)=DCMPLX(DSIN(1.D0+0.37D0*DBLE(IR)),
     1                 DCOS(0.5D0+0.91D0*DBLE(IR)))
      ENDDO
      NRM(0)=0.D0
      DO IR=1,N
        NRM(0)=NRM(0)+ABS(X(IR,1))**2
      ENDDO
      NRM(0)=DSQRT(NRM(0))
      DO IT=1,NPASS
        IF(SHIFT.NE.0.D0) XOLD=X
        DO IG=1,NG
          M=GDIM(IG)
          DO IA=GSTART(IG),GSTART(IG+1)-1
            SW_MASK(GMEM(IA))=1
          ENDDO
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,1,X,Y)
          ROW=0
          DO IA=GSTART(IG),GSTART(IG+1)-1
            IBLK=GMEM(IA)
            DO IR=1,AQ(IBLK)
              RG(ROW+IR,1)=-Y(ABASE(IBLK)+IR,1)
            ENDDO
            ROW=ROW+AQ(IBLK)
          ENDDO
          CALL ZGETRS('N',M,1,LUF(LUPOS(IG)),M,IPIV(IPOS(IG)),RG,MAXM,
     1                INFO2)
          ROW=0
          DO IA=GSTART(IG),GSTART(IG+1)-1
            IBLK=GMEM(IA)
            DO IR=1,AQ(IBLK)
              X(ABASE(IBLK)+IR,1)=X(ABASE(IBLK)+IR,1)
     1                           +BTW*RG(ROW+IR,1)
            ENDDO
            ROW=ROW+AQ(IBLK)
          ENDDO
          DO IA=GSTART(IG),GSTART(IG+1)-1
            SW_MASK(GMEM(IA))=0
          ENDDO
        ENDDO
        IF(SHIFT.NE.0.D0) THEN
          DO IR=1,N
            X(IR,1)=XOLD(IR,1)+(X(IR,1)-XOLD(IR,1))/(1.D0-SHIFT)
          ENDDO
        ENDIF
        NRM(IT)=0.D0
        DO IR=1,N
          NRM(IT)=NRM(IT)+ABS(X(IR,1))**2
        ENDDO
        NRM(IT)=DSQRT(NRM(IT))
      ENDDO
      RHO=0.D0
      IF(NRM(NPASS-3).GT.0.D0) THEN
        RHO=(NRM(NPASS)/NRM(NPASS-3))**(1.D0/3.D0)
      ENDIF
      DEALLOCATE(X,Y,RG)
      IF(ALLOCATED(XOLD)) DEALLOCATE(XOLD)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE MS_SWEEP_MF(JE,N,NRHS,B,LDB,ORDER,BETA,CHUNK,
     1                       VERBOSE,INFO)
C
C   Matrix-free block SOR series for (I-G0T) X = B.  No dense matrix is
C     stored: each step applies the streamed operator (see
C     MS_MATRIX_ACTION_BLOCK) to a chunk of target atoms only, using the
C     latest X, then updates those atoms.  CHUNK=1 is exactly block
C     Gauss-Seidel (BETA=1); larger chunks update CHUNK atoms together
C     (Jacobi inside the chunk) and give the action more parallel work.
C     LDB must equal LINMAX*NATCLU_M.  B is overwritten by X.
C     Enabled by MSSPEC_TEST_SWEEP_SERIES=2.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      USE MS_SWEEP_MOD
C
      INTEGER JE,N,NRHS,LDB,ORDER,CHUNK,VERBOSE,INFO
      REAL*8 BETA
      COMPLEX*16 B(LDB,*)
C
      COMPLEX*16, ALLOCATABLE :: X(:,:),Y(:,:)
      INTEGER, ALLOCATABLE :: IOFF(:),ISIZE(:)
      INTEGER NAT,JT,JN,LMJ,IT,IA,IA1,I0,I1,IR,IC2,NCH
      REAL*8 RES,RESB,RN,BN
C
      INFO=0
      NCH=MAX(1,CHUNK)
      NAT=0
      DO JT=1,N_PROT
        NAT=NAT+NATYP(JT)
      ENDDO
      ALLOCATE(IOFF(NAT),ISIZE(NAT))
      IA=0
      I0=0
      DO JT=1,N_PROT
        LMJ=LMAX(JT,JE)
        DO JN=1,NATYP(JT)
          IA=IA+1
          ISIZE(IA)=(LMJ+1)*(LMJ+1)
          IOFF(IA)=I0
          I0=I0+ISIZE(IA)
        ENDDO
      ENDDO
      IF(I0.NE.N) THEN
        INFO=-1
        DEALLOCATE(IOFF,ISIZE)
        RETURN
      ENDIF
      ALLOCATE(X(LDB,NRHS),Y(LDB,NRHS))
      X=(0.D0,0.D0)
      Y=(0.D0,0.D0)
      DO IT=1,ORDER
        DO IA=1,NAT,NCH
          IA1=MIN(IA+NCH-1,NAT)
          SW_LO=IA
          SW_HI=IA1
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,Y)
          I0=IOFF(IA)+1
          I1=IOFF(IA1)+ISIZE(IA1)
          X(I0:I1,1:NRHS)=X(I0:I1,1:NRHS)
     1                    +BETA*(B(I0:I1,1:NRHS)-Y(I0:I1,1:NRHS))
        ENDDO
        SW_LO=0
        SW_HI=0
        IF((VERBOSE.EQ.1).OR.(IT.EQ.ORDER)) THEN
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,Y)
          RES=0.D0
          DO IC2=1,NRHS
            RN=0.D0
            BN=0.D0
            DO IR=1,N
              RN=RN+ABS(B(IR,IC2)-Y(IR,IC2))**2
              BN=BN+ABS(B(IR,IC2))**2
            ENDDO
            IF(BN.GT.0.D0) THEN
              RESB=DSQRT(RN/BN)
              IF(RESB.GT.RES) RES=RESB
            ENDIF
          ENDDO
          WRITE(6,*) 'MSSPEC_SWEEP_MF order,beta,max rel residual =',
     1               IT,BETA,RES
        ENDIF
      ENDDO
      B(1:N,1:NRHS)=X(1:N,1:NRHS)
      DEALLOCATE(X,Y,IOFF,ISIZE)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE MS_SWEEP_SERIES(JE,N,NRHS,SM,LDS,B,LDB,ORDER,BETA,
     1                           VERBOSE,INFO)
C
C   Block SOR series (block Gauss-Seidel for BETA=1) for SM X = B,
C     SM = I - G0T.  The diagonal atom blocks of SM are the identity,
C     so one order is one in-place pass over the block rows, each row
C     using the most recently updated atoms.  B is overwritten by X.
C     Research option, enabled by MSSPEC_TEST_SWEEP_SERIES=1.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
C
      INTEGER JE,N,NRHS,LDS,LDB,ORDER,VERBOSE,INFO
      REAL*8 BETA
      COMPLEX*16 SM(LDS,*),B(LDB,*)
C
      COMPLEX*16, ALLOCATABLE :: X(:,:),R(:,:),RF(:,:)
      INTEGER, ALLOCATABLE :: IOFF(:),ISIZE(:)
      INTEGER NAT,JT,JN,LMJ,IT,IA,I0,MI,MAXBLK,IR,IC2,ITOT
      REAL*8 RES,RESB,RN,BN
      COMPLEX*16 ONEC,ZEROC
C
      ONEC=(1.D0,0.D0)
      ZEROC=(0.D0,0.D0)
      INFO=0
      NAT=0
      DO JT=1,N_PROT
        NAT=NAT+NATYP(JT)
      ENDDO
      ALLOCATE(IOFF(NAT),ISIZE(NAT))
      IA=0
      I0=0
      MAXBLK=0
      DO JT=1,N_PROT
        LMJ=LMAX(JT,JE)
        DO JN=1,NATYP(JT)
          IA=IA+1
          ISIZE(IA)=(LMJ+1)*(LMJ+1)
          IOFF(IA)=I0
          I0=I0+ISIZE(IA)
          IF(ISIZE(IA).GT.MAXBLK) MAXBLK=ISIZE(IA)
        ENDDO
      ENDDO
      IF(I0.NE.N) THEN
        INFO=-1
        DEALLOCATE(IOFF,ISIZE)
        RETURN
      ENDIF
      ALLOCATE(X(N,NRHS),R(MAXBLK,NRHS),RF(N,NRHS))
      X=ZEROC
      DO IT=1,ORDER
        DO IA=1,NAT
          MI=ISIZE(IA)
          I0=IOFF(IA)
          R(1:MI,1:NRHS)=B(I0+1:I0+MI,1:NRHS)
          CALL ZGEMM('N','N',MI,NRHS,N,-ONEC,SM(I0+1,1),LDS,X,N,
     1               ONEC,R,MAXBLK)
          X(I0+1:I0+MI,1:NRHS)=X(I0+1:I0+MI,1:NRHS)
     1                         +BETA*R(1:MI,1:NRHS)
        ENDDO
        IF((VERBOSE.EQ.1).OR.(IT.EQ.ORDER)) THEN
          RF(1:N,1:NRHS)=B(1:N,1:NRHS)
          CALL ZGEMM('N','N',N,NRHS,N,-ONEC,SM,LDS,X,N,ONEC,RF,N)
          RES=0.D0
          DO IC2=1,NRHS
            RN=0.D0
            BN=0.D0
            DO IR=1,N
              RN=RN+DBLE(RF(IR,IC2))**2+DIMAG(RF(IR,IC2))**2
              BN=BN+DBLE(B(IR,IC2))**2+DIMAG(B(IR,IC2))**2
            ENDDO
            IF(BN.GT.0.D0) THEN
              RESB=DSQRT(RN/BN)
              IF(RESB.GT.RES) RES=RESB
            ENDIF
          ENDDO
          WRITE(6,*) 'MSSPEC_SWEEP order,beta,max rel residual =',
     1               IT,BETA,RES
        ENDIF
      ENDDO
      B(1:N,1:NRHS)=X(1:N,1:NRHS)
      DEALLOCATE(X,R,RF,IOFF,ISIZE)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE INV_MAT_MS(JE,TAU,SRC_COMP,NCOMP)
C
C   This subroutine stores the multiple scattering matrix and computes 
C     the scattering path operator TAU^{j 0} exactly, without explicitely 
C     using the inverse matrix.
C
C                           (Photoelectron case)
C
C                                         Last modified : 28 Mar 2007
C
      USE DIM_MOD
C
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD

C      PARAMETER(NLTWO=2*NL_M)
C
      COMPLEX*16 HL1(0:2*NL_M)
      COMPLEX*16, ALLOCATABLE :: SM(:,:)
      COMPLEX*16 IN(LINMAX*NATCLU_M,LINMAX)
      COMPLEX SRC_COMP(LINFMAX,LINFMAX)
      COMPLEX*16 SUM_L,ONEC,IC,ZEROC
      COMPLEX*16 YLM(0:2*NL_M,-2*NL_M:2*NL_M),TLJ,TLK,EXPKJ
      COMPLEX*16 XTEST(LINMAX*NATCLU_M)
      COMPLEX*16 YTEST(LINMAX*NATCLU_M),YREF(LINMAX*NATCLU_M)
      COMPLEX*16, ALLOCATABLE :: XBLOCK(:,:),BBLOCK(:,:)
      REAL*8, ALLOCATABLE :: RBLOCK(:)
      INTEGER, ALLOCATABLE :: ITBLOCK(:),INFOBLOCK(:)
C
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
C
      REAL*8 PI,ATTKJ,GNT(0:N_GAUNT),XKJ,YKJ,ZKJ,RKJ,ZDKJ,KRKJ
C
      INTEGER IPIV(LINMAX*NATCLU_M),RHS_SLOT(LINMAX)
      INTEGER RHS_NRHS,IRHS,PACK_RHS,PACK_STATUS,L_RHS,CHECK_MV
      INTEGER NACTIVE,NTYP_COUNT
      INTEGER NCOMP,ICOMP
      INTEGER IBATCH,NBATCH,IBLOCK_SIZE,IBLOCK_START
      INTEGER USE_GMRES,GMRES_MAXIT,GMRES_INFO,GMRES_FAIL
      INTEGER GMRES_ALLOW_INEXACT
      INTEGER USE_TREE_SERIES,TREE_ORDER,TREE_INFO
      INTEGER USE_SWEEP,SWEEP_ORDER,SWEEP_VERB,SWEEP_STATUS,SWEEP_INFO
      INTEGER SWEEP_CHUNK,SWEEP_GATOMS,SWEEP_MAXORD
      REAL*8 SWEEP_RESTOL
      REAL*8 SWEEP_BETA,SWEEP_SHIFT
      CHARACTER*32 SWEEP_ENV
      INTEGER DENSE_FALLBACK,FB_STATUS,FB_INFO
      REAL*8 DENSE_MAX_MIB,DENSE_MIB
      CHARACTER*32 FB_ENV
      COMPLEX*16, ALLOCATABLE :: BSAVE(:,:)
      REAL*8 ERR_MV,NRM_MV,MAX_SM,MAX_X,MAX_REF,MAX_TEST
      REAL*8 GMRES_RTOL,GMRES_RESID
C
      CHARACTER*1 CH
      CHARACTER*8 PACK_ENV
      CHARACTER*32 GMRES_ENV
      CHARACTER*32 TREE_ENV
C
      DATA PI /3.1415926535898D0/
C
      ONEC=(1.D0,0.D0)
      IC=(0.D0,1.D0)
      ZEROC=(0.D0,0.D0)
      USE_GMRES=0
      USE_TREE_SERIES=0
      TREE_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TEST_TREE_SERIES',
     1                              TREE_ENV,STATUS=TREE_INFO)
      IF(TREE_INFO.EQ.0) THEN
        IF(TREE_ENV(1:1).EQ.'1') THEN
          USE_TREE_SERIES=1
          USE_GMRES=1
        ENDIF
      ENDIF
      USE_SWEEP=0
      SWEEP_ORDER=6
      SWEEP_BETA=0.8D0
      SWEEP_SHIFT=0.D0
      SWEEP_VERB=0
      SWEEP_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TEST_SWEEP_SERIES',
     1                              SWEEP_ENV,STATUS=SWEEP_STATUS)
      IF(SWEEP_STATUS.EQ.0) THEN
        IF(SWEEP_ENV(1:1).EQ.'1') USE_SWEEP=1
        IF(SWEEP_ENV(1:1).EQ.'2') USE_SWEEP=2
        IF(SWEEP_ENV(1:1).EQ.'3') USE_SWEEP=3
      ENDIF
      SWEEP_CHUNK=1
      SWEEP_GATOMS=0
      SWEEP_RESTOL=0.03D0
      SWEEP_MAXORD=12
      IF(USE_SWEEP.GE.1) THEN
        IF(USE_SWEEP.EQ.3) SWEEP_ORDER=2
        SWEEP_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_ORDER',
     1                                SWEEP_ENV,STATUS=SWEEP_STATUS)
        IF(SWEEP_STATUS.EQ.0) READ(SWEEP_ENV,*,IOSTAT=SWEEP_INFO)
     1                             SWEEP_ORDER
        SWEEP_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_BETA',
     1                                SWEEP_ENV,STATUS=SWEEP_STATUS)
        IF(SWEEP_STATUS.EQ.0) READ(SWEEP_ENV,*,IOSTAT=SWEEP_INFO)
     1                             SWEEP_BETA
        SWEEP_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_CHUNK',
     1                                SWEEP_ENV,STATUS=SWEEP_STATUS)
        IF(SWEEP_STATUS.EQ.0) READ(SWEEP_ENV,*,IOSTAT=SWEEP_INFO)
     1                             SWEEP_CHUNK
        SWEEP_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_GROUP_ATOMS',
     1                                SWEEP_ENV,STATUS=SWEEP_STATUS)
        IF(SWEEP_STATUS.EQ.0) READ(SWEEP_ENV,*,IOSTAT=SWEEP_INFO)
     1                             SWEEP_GATOMS
        SWEEP_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_RESTOL',
     1                                SWEEP_ENV,STATUS=SWEEP_STATUS)
        IF(SWEEP_STATUS.EQ.0) READ(SWEEP_ENV,*,IOSTAT=SWEEP_INFO)
     1                             SWEEP_RESTOL
        SWEEP_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_SHIFT',
     1                                SWEEP_ENV,STATUS=SWEEP_STATUS)
        IF(SWEEP_STATUS.EQ.0) READ(SWEEP_ENV,*,IOSTAT=SWEEP_INFO)
     1                             SWEEP_SHIFT
        SWEEP_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_MAXORDER',
     1                                SWEEP_ENV,STATUS=SWEEP_STATUS)
        IF(SWEEP_STATUS.EQ.0) READ(SWEEP_ENV,*,IOSTAT=SWEEP_INFO)
     1                             SWEEP_MAXORD
        IF((USE_SWEEP.EQ.2).OR.(USE_SWEEP.EQ.3)) USE_GMRES=1
        SWEEP_ENV='0'
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_VERBOSE',
     1                                SWEEP_ENV,STATUS=SWEEP_STATUS)
        IF(SWEEP_STATUS.EQ.0) THEN
          IF(SWEEP_ENV(1:1).EQ.'1') SWEEP_VERB=1
        ENDIF
      ENDIF
      GMRES_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TEST_STREAMED_GMRES',
     1                              GMRES_ENV,STATUS=GMRES_INFO)
      IF(GMRES_INFO.EQ.0) THEN
        IF(GMRES_ENV(1:1).EQ.'1') USE_GMRES=1
      ENDIF
      CHECK_MV=0
      PACK_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_CHECK_MV',PACK_ENV,
     1                              STATUS=PACK_STATUS)
      IF(PACK_STATUS.EQ.0) THEN
        IF(PACK_ENV(1:1).EQ.'1') CHECK_MV=1
      ENDIF
      RHS_NRHS=0
      PACK_RHS=1
      PACK_ENV='1'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_PACK_RHS',PACK_ENV,
     1                              STATUS=PACK_STATUS)
      IF(PACK_STATUS.EQ.0) THEN
        IF(PACK_ENV(1:1).EQ.'0') PACK_RHS=0
      ENDIF
      DO IRHS=1,LINMAX
        RHS_SLOT(IRHS)=0
      ENDDO
      IBESS=3
      CH='N'
C     The dense operator is square only at the active energy-dependent
C     angular cutoff.  Count its true dimension before allocating it;
C     LINMAX*NATCLU_M is only an upper bound and may be much larger.
      NACTIVE=0
      DO JTYP=1,N_PROT
        LMJ=LMAX(JTYP,JE)
        NTYP_COUNT=NATYP(JTYP)
        NACTIVE=NACTIVE+NTYP_COUNT*(LMJ+1)*(LMJ+1)
      ENDDO
C
C  Construction of the multiple scattering matrix MS = (I-GoT). 
C    Elements are stored using a linear index LINJ representing 
C    (J,LJ)
C
      IF((USE_GMRES.EQ.0).OR.(CHECK_MV.EQ.1)) THEN
      ALLOCATE(SM(NACTIVE,NACTIVE))
      IF(NCOMP.GT.0) IN(1:NACTIVE,1:NCOMP)=ZEROC
      JLIN=0
      DO JTYP=1,N_PROT
        NBTYPJ=NATYP(JTYP)
        LMJ=LMAX(JTYP,JE)
        DO JNUM=1,NBTYPJ
          JATL=NCORR(JNUM,JTYP)
          XJ=SYM_AT(1,JATL)
          YJ=SYM_AT(2,JATL)
          ZJ=SYM_AT(3,JATL)
C
          DO LJ=0,LMJ
            ILJ=LJ*LJ+LJ+1
            TLJ=DCMPLX(TL(LJ,1,JTYP,JE))
            DO MJ=-LJ,LJ
              INDJ=ILJ+MJ
              JLIN=JLIN+1
C
C             Pack the absorber channels selected by LF1:LF2:ISTEP_LF.
C             This skips angular-momentum channels that cannot contribute.
C
              IF((JTYP.EQ.1).AND.(JNUM.EQ.1)) THEN
                IF(PACK_RHS.EQ.1) THEN
                 IF((LJ.GE.LF1).AND.(LJ.LE.LF2)) THEN
                  IF(MOD(LJ-LF1,ISTEP_LF).EQ.0) THEN
                  RHS_NRHS=RHS_NRHS+1
                  RHS_SLOT(INDJ)=RHS_NRHS
                  ENDIF
                 ENDIF
                ELSEIF(LJ.LE.LF2) THEN
                  RHS_SLOT(INDJ)=JLIN
                ENDIF
              ENDIF
C
              KLIN=0
              DO KTYP=1,N_PROT
                NBTYPK=NATYP(KTYP)
                LMK=LMAX(KTYP,JE)
                DO KNUM=1,NBTYPK
                  KATL=NCORR(KNUM,KTYP)
                  IF(KATL.NE.JATL) THEN
                    XKJ=DBLE(SYM_AT(1,KATL)-XJ)
                    YKJ=DBLE(SYM_AT(2,KATL)-YJ)
                    ZKJ=DBLE(SYM_AT(3,KATL)-ZJ)
                    RKJ=DSQRT(XKJ*XKJ+YKJ*YKJ+ZKJ*ZKJ)
                    KRKJ=DBLE(VK(JE))*RKJ
                    ATTKJ=DEXP(-DIMAG(DCMPLX(VK(JE)))*RKJ)
                    EXPKJ=(XKJ+IC*YKJ)/RKJ
                    ZDKJ=ZKJ/RKJ
                    CALL SPH_HAR2(2*NL_M,ZDKJ,EXPKJ,YLM,LMJ+LMK)
                    CALL BESPHE2(LMJ+LMK+1,IBESS,KRKJ,HL1)
                  ENDIF
C
                  DO LK=0,LMK
                    ILK=LK*LK+LK+1
                    L_MIN=ABS(LK-LJ)
                    L_MAX=LK+LJ
                    TLK=DCMPLX(TL(LK,1,KTYP,JE))
                    DO MK=-LK,LK
                      INDK=ILK+MK
                      KLIN=KLIN+1
                      IF((USE_GMRES.EQ.0).OR.(CHECK_MV.EQ.1))
     1                  SM(KLIN,JLIN)=ZEROC
                      SUM_L=ZEROC
                      IF(KATL.NE.JATL) THEN
                        CALL GAUNT2(LK,MK,LJ,MJ,GNT)
C
                        DO L=L_MIN,L_MAX,2
                          M=MJ-MK
                          IF(ABS(M).LE.L) THEN
                            SUM_L=SUM_L+(IC**L)*HL1(L)*
     1                                   YLM(L,M)*GNT(L)
                          ENDIF
                        ENDDO
                        SUM_L=SUM_L*ATTKJ*4.D0*PI*IC
                      ELSE
                        SUM_L=ZEROC
                      ENDIF
C
                      IF(KLIN.EQ.JLIN) THEN
                         IF((USE_GMRES.EQ.0).OR.(CHECK_MV.EQ.1))
     1                     SM(KLIN,JLIN)=ONEC-TLK*SUM_L
                         IF(NCOMP.GT.0) THEN
                           IF((JTYP.EQ.1).AND.(JNUM.EQ.1)) THEN
                             DO ICOMP=1,NCOMP
                               IN(KLIN,ICOMP)=SRC_COMP(INDJ,ICOMP)
                             ENDDO
                           ENDIF
                         ELSEIF((JTYP.EQ.1).AND.(JNUM.EQ.1).AND.
     1                          (RHS_SLOT(INDJ).GT.0)) THEN
                           IN(KLIN,RHS_SLOT(INDJ))=ONEC
                         ENDIF
                      ELSE
                         IF((USE_GMRES.EQ.0).OR.(CHECK_MV.EQ.1))
     1                     SM(KLIN,JLIN)=-TLK*SUM_L
                         IF(NCOMP.EQ.0.AND.(JTYP.EQ.1).AND.
     1                      (JNUM.EQ.1).AND.
     2                      (RHS_SLOT(INDJ).GT.0)) THEN
                           IN(KLIN,RHS_SLOT(INDJ))=ZEROC
                         ENDIF
                      ENDIF
C
                    ENDDO
                  ENDDO
C
                ENDDO
              ENDDO
C
            ENDDO
          ENDDO
C
      ENDDO
      ENDDO
      ELSE
C       In matrix-free mode only form the absorber source vectors. Skip
C       evaluating every dense matrix element during setup.
        JLIN=0
        DO JTYP=1,N_PROT
          LMJ=LMAX(JTYP,JE)
          DO JNUM=1,NATYP(JTYP)
            DO LJ=0,LMJ
              ILJ=LJ*LJ+LJ+1
              DO MJ=-LJ,LJ
                JLIN=JLIN+1
                INDJ=ILJ+MJ
                IF((JTYP.EQ.1).AND.(JNUM.EQ.1)) THEN
                  IF(PACK_RHS.EQ.1) THEN
                    IF((LJ.GE.LF1).AND.(LJ.LE.LF2).AND.
     1                 (MOD(LJ-LF1,ISTEP_LF).EQ.0)) THEN
                      RHS_NRHS=RHS_NRHS+1
                      RHS_SLOT(INDJ)=RHS_NRHS
                    ENDIF
                  ELSEIF(LJ.LE.LF2) THEN
                    RHS_SLOT(INDJ)=JLIN
                  ENDIF
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        IF(PACK_RHS.EQ.1) THEN
          LW2=RHS_NRHS
        ELSE
          L_RHS=MIN(LF2,LMAX(1,JE))
          IF(L_RHS.LT.0) L_RHS=0
          LW2=(L_RHS+1)*(L_RHS+1)
        ENDIF
        IF(NCOMP.GT.0) LW2=NCOMP
        DO IRHS=1,LW2
          IN(1:JLIN,IRHS)=ZEROC
        ENDDO
        JLIN=0
        DO JTYP=1,N_PROT
          LMJ=LMAX(JTYP,JE)
          DO JNUM=1,NATYP(JTYP)
            DO LJ=0,LMJ
              ILJ=LJ*LJ+LJ+1
              DO MJ=-LJ,LJ
                JLIN=JLIN+1
                INDJ=ILJ+MJ
                IF(NCOMP.GT.0) THEN
                  IF((JTYP.EQ.1).AND.(JNUM.EQ.1)) THEN
                    DO ICOMP=1,NCOMP
                      IN(JLIN,ICOMP)=SRC_COMP(INDJ,ICOMP)
                    ENDDO
                  ENDIF
                ELSEIF((JTYP.EQ.1).AND.(JNUM.EQ.1).AND.
     1                 (RHS_SLOT(INDJ).GT.0)) THEN
                  IN(JLIN,RHS_SLOT(INDJ))=ONEC
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF
C
C     Optional exact-action check. It compares the streamed operator
C     against the dense matrix assembled above on one reproducible vector.
      IF(CHECK_MV.EQ.1) THEN
        DO I=1,JLIN
          XTEST(I)=DCMPLX(DSIN(DBLE(I)*0.173D0),
     1                    DCOS(DBLE(I)*0.119D0))
        ENDDO
        CALL ZGEMV('N',JLIN,JLIN,ONEC,SM,NACTIVE,
     1             XTEST,1,ZEROC,YREF,1)
        CALL MS_MATRIX_ACTION(JE,JLIN,XTEST,YTEST)
        ERR_MV=0.D0
        NRM_MV=0.D0
        DO I=1,JLIN
          ERR_MV=ERR_MV+ABS(YTEST(I)-YREF(I))**2
          NRM_MV=NRM_MV+ABS(YREF(I))**2
        ENDDO
        MAX_SM=MAXVAL(ABS(SM(1:JLIN,1:JLIN)))
        MAX_X=MAXVAL(ABS(XTEST(1:JLIN)))
        MAX_REF=MAXVAL(ABS(YREF(1:JLIN)))
        MAX_TEST=MAXVAL(ABS(YTEST(1:JLIN)))
        ERR_MV=DSQRT(ERR_MV)/MAX(DSQRT(NRM_MV),1.D-300)
        WRITE(6,*) 'MSSPEC_CHECK_MV relative error =',ERR_MV
        WRITE(6,*) 'MSSPEC_CHECK_MV max(SM,x,ref,stream)=',
     1             MAX_SM,MAX_X,MAX_REF,MAX_TEST
C       Check the cached block action against that same dense reference.
        ALLOCATE(XBLOCK(JLIN,1),BBLOCK(JLIN,1))
        XBLOCK(:,1)=XTEST(1:JLIN)
        CALL MS_MATRIX_ACTION_BLOCK(JE,JLIN,1,XBLOCK,BBLOCK)
        ERR_MV=DSQRT(SUM(ABS(BBLOCK(:,1)-YREF(1:JLIN))**2))
     1         /MAX(DSQRT(NRM_MV),1.D-300)
        WRITE(6,*) 'MSSPEC_CHECK_MV_BLOCK relative error =',ERR_MV
        DEALLOCATE(XBLOCK,BBLOCK)
      ENDIF
C
C     Solve only the packed absorber channels selected by the PED final-L
C     range. Channels excluded by ISTEP_LF cannot contribute to the output.
      IF(PACK_RHS.EQ.1) THEN
        LW2=RHS_NRHS
      ELSE
        L_RHS=MIN(LF2,LMAX(1,JE))
        IF(L_RHS.LT.0) L_RHS=0
        LW2=(L_RHS+1)*(L_RHS+1)
      ENDIF
      IF(NCOMP.GT.0) LW2=NCOMP
      IF(NCOMP.GT.0) WRITE(6,*)
     1   'MSSPEC_SOURCE_COMPRESSION raw_rhs,combined_rhs=',
     2   RHS_NRHS,NCOMP
C
C   Partial inversion of the multiple scattering matrix MS and 
C     multiplication by T : the LAPACK subroutine performing 
C
C                          A * x = b
C
C     is used where b is the block column corresponding to 
C     the absorber 0 in the identity matrix. x is then TAU^{j 0}.
C
      GMRES_FAIL=0
      GMRES_ALLOW_INEXACT=0
      IF(USE_TREE_SERIES.EQ.1) THEN
        TREE_ORDER=2
        TREE_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_SERIES_ORDER',
     1                                TREE_ENV,STATUS=TREE_INFO)
        IF(TREE_INFO.EQ.0) THEN
          READ(TREE_ENV,*,IOSTAT=TREE_INFO) TREE_ORDER
          IF(TREE_INFO.NE.0) TREE_ORDER=2
        ENDIF
        IF(TREE_ORDER.LT.1.OR.TREE_ORDER.GT.30) THEN
          WRITE(6,*) 'MSSPEC_TREE_SERIES_ORDER must be 1..30'
          STOP 98
        ENDIF
C       Keep the right-hand sides: the tree solver overwrites IN.
        ALLOCATE(BSAVE(JLIN,MAX(LW2,1)))
        IF(LW2.GT.0) BSAVE(1:JLIN,1:LW2)=IN(1:JLIN,1:LW2)
        CALL MS_TREE_SERIES_BATCH(JE,JLIN,LW2,IN,TREE_ORDER,
     1                            TREE_INFO)
        IF(TREE_INFO.NE.0) THEN
          WRITE(6,*) 'MSSPEC_TEST_TREE_SERIES failed, info=',TREE_INFO
C         Fallback level 2: dense LU, if allowed and within the budget.
          DENSE_FALLBACK=1
          FB_ENV=' '
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_FALLBACK_DENSE',
     1                                  FB_ENV,STATUS=FB_STATUS)
          IF(FB_STATUS.EQ.0.AND.FB_ENV(1:1).EQ.'0') DENSE_FALLBACK=0
          DENSE_MAX_MIB=4096.D0
          FB_ENV=' '
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_FALLBACK_DENSE_MAX_MIB',
     1                                  FB_ENV,STATUS=FB_STATUS)
          IF(FB_STATUS.EQ.0) THEN
            READ(FB_ENV,*,IOSTAT=FB_INFO) DENSE_MAX_MIB
            IF(FB_INFO.NE.0) DENSE_MAX_MIB=4096.D0
          ENDIF
          DENSE_MIB=16.D0*DBLE(NACTIVE)*DBLE(NACTIVE)/1048576.D0
          IF(DENSE_FALLBACK.EQ.1.AND.DENSE_MIB.LE.DENSE_MAX_MIB) THEN
            WRITE(6,*) 'MSSPEC_SOLVER_STATUS je,info,fb,MiB=',
     1                 JE,TREE_INFO,'dense_lu',DENSE_MIB
            ALLOCATE(SM(NACTIVE,NACTIVE))
            CALL MS_DENSE_ASSEMBLE(JE,JLIN,SM,NACTIVE,FB_INFO)
            IF(FB_INFO.NE.0) THEN
              WRITE(6,*) 'MSSPEC_SOLVER_STATUS dense assembly failed'
              STOP 99
            ENDIF
            IF(LW2.GT.0) IN(1:JLIN,1:LW2)=BSAVE(1:JLIN,1:LW2)
            GMRES_FAIL=1
          ELSE
            WRITE(6,*) 'MSSPEC_SOLVER_STATUS je,tree_info,fallback=',
     1                 JE,TREE_INFO,'none_available(dense disabled or',
     2                 ' above MSSPEC_FALLBACK_DENSE_MAX_MIB)'
            STOP 99
          ENDIF
        ENDIF
        DEALLOCATE(BSAVE)
      ELSEIF(USE_SWEEP.EQ.3) THEN
        CALL MS_SWEEP_GRP(JE,JLIN,LW2,IN,LINMAX*NATCLU_M,SWEEP_ORDER,
     1                    SWEEP_BETA,SWEEP_GATOMS,SWEEP_RESTOL,
     2                    SWEEP_MAXORD,SWEEP_VERB,SWEEP_SHIFT,
     3                    SWEEP_INFO)
        IF(SWEEP_INFO.GT.0) THEN
C         Not converged: exact dense LU fallback (IN is untouched).
          DENSE_MAX_MIB=4096.D0
          FB_ENV=' '
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_FALLBACK_DENSE_MAX_MIB',
     1                                  FB_ENV,STATUS=FB_STATUS)
          IF(FB_STATUS.EQ.0) THEN
            READ(FB_ENV,*,IOSTAT=FB_INFO) DENSE_MAX_MIB
            IF(FB_INFO.NE.0) DENSE_MAX_MIB=4096.D0
          ENDIF
          DENSE_MIB=16.D0*DBLE(NACTIVE)*DBLE(NACTIVE)/1048576.D0
          WRITE(6,*) 'MSSPEC_SWEEP_GRP falling back to dense LU, MiB =',
     1               DENSE_MIB
          IF(DENSE_MIB.GT.DENSE_MAX_MIB) THEN
            WRITE(6,*) 'MSSPEC_SWEEP_GRP: dense fallback above',
     1                 ' MSSPEC_FALLBACK_DENSE_MAX_MIB; stopping'
            STOP 99
          ENDIF
          ALLOCATE(SM(NACTIVE,NACTIVE))
          CALL MS_DENSE_ASSEMBLE(JE,JLIN,SM,NACTIVE,FB_INFO)
          IF(FB_INFO.NE.0) THEN
            WRITE(6,*) 'MSSPEC_SWEEP_GRP dense assembly failed'
            STOP 99
          ENDIF
          GMRES_FAIL=1
        ELSEIF(SWEEP_INFO.NE.0) THEN
          WRITE(6,*) 'MSSPEC_SWEEP_GRP failed, info =',SWEEP_INFO
          STOP 96
        ENDIF
      ELSEIF(USE_SWEEP.EQ.2) THEN
        CALL MS_SWEEP_MF(JE,JLIN,LW2,IN,LINMAX*NATCLU_M,SWEEP_ORDER,
     1                   SWEEP_BETA,SWEEP_CHUNK,SWEEP_VERB,SWEEP_INFO)
        IF(SWEEP_INFO.NE.0) THEN
          WRITE(6,*) 'MSSPEC_SWEEP_MF failed, info =',SWEEP_INFO
          STOP 96
        ENDIF
      ELSEIF(USE_GMRES.EQ.1) THEN
        GMRES_ENV='0'
        CALL GET_ENVIRONMENT_VARIABLE(
     1      'MSSPEC_STREAMED_GMRES_ALLOW_INEXACT',GMRES_ENV,
     2      STATUS=GMRES_INFO)
        IF(GMRES_INFO.EQ.0) THEN
          IF(GMRES_ENV(1:1).EQ.'1') GMRES_ALLOW_INEXACT=1
        ENDIF
        GMRES_RTOL=1.D-4
        GMRES_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_STREAMED_GMRES_RTOL',
     1                                GMRES_ENV,STATUS=GMRES_INFO)
        IF(GMRES_INFO.EQ.0) THEN
          READ(GMRES_ENV,*,IOSTAT=GMRES_INFO) GMRES_RTOL
          IF(GMRES_INFO.NE.0) GMRES_RTOL=1.D-4
        ENDIF
        GMRES_MAXIT=80
        GMRES_ENV=' '
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_STREAMED_GMRES_MAXIT',
     1                                GMRES_ENV,STATUS=GMRES_INFO)
        IF(GMRES_INFO.EQ.0) THEN
          READ(GMRES_ENV,*,IOSTAT=GMRES_INFO) GMRES_MAXIT
          IF(GMRES_INFO.NE.0) GMRES_MAXIT=80
        ENDIF
        IF(LW2.GT.0) THEN
        IBLOCK_SIZE=MIN(4,LW2)
        ALLOCATE(XBLOCK(JLIN,IBLOCK_SIZE),
     1           BBLOCK(JLIN,IBLOCK_SIZE),RBLOCK(IBLOCK_SIZE),
     2           ITBLOCK(IBLOCK_SIZE),INFOBLOCK(IBLOCK_SIZE))
        DO IBLOCK_START=1,LW2,IBLOCK_SIZE
          NBATCH=MIN(IBLOCK_SIZE,LW2-IBLOCK_START+1)
          DO IBATCH=1,NBATCH
            IRHS=IBLOCK_START+IBATCH-1
            BBLOCK(1:JLIN,IBATCH)=IN(1:JLIN,IRHS)
          ENDDO
          CALL MS_GMRES_BATCH(JE,JLIN,NBATCH,BBLOCK,XBLOCK,
     1       GMRES_RTOL,GMRES_MAXIT,ITBLOCK,INFOBLOCK,RBLOCK)
          DO IBATCH=1,NBATCH
            IRHS=IBLOCK_START+IBATCH-1
            WRITE(6,*) 'MSSPEC_STREAMED_GMRES rhs,it,info,res=',
     1          IRHS,ITBLOCK(IBATCH),INFOBLOCK(IBATCH),RBLOCK(IBATCH)
            IF(INFOBLOCK(IBATCH).NE.0) GMRES_FAIL=1
            IN(1:JLIN,IRHS)=XBLOCK(1:JLIN,IBATCH)
          ENDDO
        ENDDO
        DEALLOCATE(XBLOCK,BBLOCK,RBLOCK,ITBLOCK,INFOBLOCK)
        ENDIF
        IF(GMRES_FAIL.EQ.1) THEN
          IF(GMRES_ALLOW_INEXACT.EQ.1) THEN
            WRITE(6,*) 'MSSPEC_STREAMED_GMRES using unconverged iterate'
          ELSE
            WRITE(6,*) 'MSSPEC_STREAMED_GMRES failed; no dense matrix'
            STOP 97
          ENDIF
        ENDIF
      ENDIF
      IF((USE_SWEEP.EQ.1).AND.(USE_GMRES.EQ.0)) THEN
        CALL MS_SWEEP_SERIES(JE,JLIN,LW2,SM,NACTIVE,IN,
     1                       LINMAX*NATCLU_M,SWEEP_ORDER,SWEEP_BETA,
     2                       SWEEP_VERB,SWEEP_INFO)
        IF(SWEEP_INFO.NE.0) THEN
          WRITE(6,*) 'MSSPEC_SWEEP failed, info =',SWEEP_INFO
          STOP 96
        ENDIF
      ELSEIF((USE_GMRES.EQ.0).OR.(GMRES_FAIL.EQ.1)) THEN
        CALL ZGETRF(JLIN,JLIN,SM,NACTIVE,IPIV,INFO1)
        IF(INFO1.NE.0) THEN
          WRITE(6,*) '     --->  INFO1 =',INFO1
        ELSE
          CALL ZGETRS(CH,JLIN,LW2,SM,NACTIVE,IPIV,
     1                IN,LINMAX*NATCLU_M,INFO)
        ENDIF
      ENDIF
C
C   Storage of the Tau matrix
C
      JLIN=0
      DO JTYP=1,N_PROT
        NBTYPJ=NATYP(JTYP)
        LMJ=LMAX(JTYP,JE) 
        DO JNUM=1,NBTYPJ
          JATL=NCORR(JNUM,JTYP)
C
          DO LJ=0,LMJ
            ILJ=LJ*LJ+LJ+1
            TLJ=DCMPLX(TL(LJ,1,JTYP,JE))
            DO MJ=-LJ,LJ
              INDJ=ILJ+MJ
              JLIN=JLIN+1
C
              KLIN=0
              DO KTYP=1,N_PROT
                NBTYPK=NATYP(KTYP)
                LMK=LMAX(KTYP,JE)
                DO KNUM=1,NBTYPK
                  KATL=NCORR(KNUM,KTYP)
C
                  DO LK=0,LMK
                    ILK=LK*LK+LK+1
                    DO MK=-LK,LK
                      INDK=ILK+MK
                      KLIN=KLIN+1
                      IF(NCOMP.GT.0) THEN
                        IF((JATL.EQ.1).AND.(INDJ.EQ.1)) THEN
                          DO ICOMP=1,NCOMP
                            TAU(INDK,ICOMP,KATL)=
     1                           CMPLX(IN(KLIN,ICOMP))
                          ENDDO
                        ENDIF
                      ELSEIF((JATL.EQ.1).AND.
     1                       (RHS_SLOT(INDJ).GT.0)) THEN
                        TAU(INDK,INDJ,KATL)=
     1                    CMPLX(IN(KLIN,RHS_SLOT(INDJ))*TLJ)
                      ENDIF
                    ENDDO
                  ENDDO
C
                ENDDO
              ENDDO
C
            ENDDO
          ENDDO
C
        ENDDO
      ENDDO
C
      IF(ALLOCATED(SM)) DEALLOCATE(SM)
      RETURN
C
      END

C=======================================================================
C
      SUBROUTINE MS_TREE_SERIES_BATCH(JE,N,NRHS,B,ORDER,INFO)
C
C   Exact block-tree solve with a finite preconditioned correction series.
C   The tree matrix contains the production diagonal and exact pair blocks.
C   Iteration is x <- A_T**(-1) (b - (A-A_T)x).
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      INTEGER JE,N,NRHS,ORDER,INFO
      INTEGER I,J,K,L,T,NA,JTYP,JNUM,SITE,POS,QI,QP,QC,NMAX
      INTEGER, ALLOCATABLE :: STYPE(:),SNUM(:),Q(:),START(:)
      INTEGER, ALLOCATABLE :: PARENT(:),VISIT(:),IPIV(:,:),CHILD(:)
      COMPLEX*16, ALLOCATABLE :: LU(:,:,:),EP(:,:,:),EC(:,:,:)
      COMPLEX*16, ALLOCATABLE :: X(:,:),BSRC(:,:),FULL(:,:),TREE(:,:)
      COMPLEX*16, ALLOCATABLE :: WORK(:,:),TMP(:,:)
      COMPLEX*16, ALLOCATABLE :: DBLOCK(:,:)
      REAL*8, ALLOCATABLE :: BEST(:),WEIGHT(:,:)
      REAL*8 D2,DX,DY,DZ,TREE_FROB2,OMIT_FROB2,TOTAL_FROB2
      INTEGER INFO2,NR,USE_TREE_DIAG,DIAG_STATUS,PROBE_COUNT
      INTEGER USE_TREE_PROBE,PROBE_STATUS
      INTEGER TREE_SELECT,TREE_SELECT_STATUS
      INTEGER USE_ANDERSON,ANDERSON_STATUS,HAVE_PREV
      INTEGER USE_ANDERSON_PER_RHS,PER_RHS_STATUS
      INTEGER USE_ANDERSON_DEPTH2,DEPTH2_STATUS
      INTEGER USE_TREE_BICGSTAB,BICGSTAB_STATUS
      INTEGER USE_TREE_GMRES,GMRES_STATUS,GMRES_RESTART
      INTEGER GMRES_RESTART_STATUS
      INTEGER USE_TREE_IDR,IDR_STATUS,IDR_INFO,IDR_ORDER
      INTEGER IDR_ORDER_STATUS
      INTEGER BICGSTAB_INFO
      CHARACTER*32 TREE_DIAG_ENV
      CHARACTER*32 TREE_PROBE_ENV
      CHARACTER*32 TREE_PROBE_COUNT_ENV
      CHARACTER*32 TREE_SELECT_ENV
      CHARACTER*32 ANDERSON_ENV
      CHARACTER*32 ANDERSON_PER_RHS_ENV
      CHARACTER*32 ANDERSON_DEPTH2_ENV
      CHARACTER*32 BICGSTAB_ENV,BICGSTAB_TOL_ENV
      CHARACTER*32 GMRES_ENV,GMRES_RESTART_ENV
      CHARACTER*32 IDR_ENV
      CHARACTER*32 IDR_ORDER_ENV
      COMPLEX*16, ALLOCATABLE :: DBLOCK1(:,:),DBLOCK2(:,:)
      COMPLEX*16, ALLOCATABLE :: RPREV(:,:),FPREV(:,:)
      COMPLEX*16, ALLOCATABLE :: RPREV2(:,:),FPREV2(:,:)
      COMPLEX*16 NUMERATOR,GAMMA(NRHS)
      COMPLEX*16 H12,BETA1,BETA2,GAMMA1,GAMMA2
      COMPLEX*16 DIFF1,DIFF2
      REAL*8 DENOMINATOR
      REAL*8 H11,H22,DET
      REAL*8 BICGSTAB_TOL
      COMPLEX*16 B(LINMAX*NATCLU_M,NRHS)
      INTEGER*8 TC0,TC1,TC2,TCR
      INTEGER VERIFY_RES
C
      CALL SYSTEM_CLOCK(TC0,TCR)
      INFO=0
      NA=0
      USE_TREE_DIAG=0
      USE_TREE_PROBE=0
      TREE_SELECT=0
      USE_ANDERSON=0
      USE_ANDERSON_PER_RHS=0
      USE_ANDERSON_DEPTH2=0
      USE_TREE_BICGSTAB=0
      USE_TREE_IDR=0
      USE_TREE_GMRES=0
      HAVE_PREV=0
      TREE_SELECT_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_SELECTION',
     1                              TREE_SELECT_ENV,
     2                              STATUS=TREE_SELECT_STATUS)
      IF(TREE_SELECT_STATUS.EQ.0) THEN
        IF(TREE_SELECT_ENV(1:1).EQ.'1') TREE_SELECT=1
      ENDIF
      ANDERSON_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_ANDERSON',
     1                              ANDERSON_ENV,
     2                              STATUS=ANDERSON_STATUS)
      IF(ANDERSON_STATUS.EQ.0) THEN
        IF(ANDERSON_ENV(1:1).EQ.'1') USE_ANDERSON=1
      ENDIF
      ANDERSON_PER_RHS_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_ANDERSON_PER_RHS',
     1       ANDERSON_PER_RHS_ENV,STATUS=PER_RHS_STATUS)
      IF(PER_RHS_STATUS.EQ.0) THEN
        IF(ANDERSON_PER_RHS_ENV(1:1).EQ.'1')
     1       USE_ANDERSON_PER_RHS=1
      ENDIF
      ANDERSON_DEPTH2_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_ANDERSON_DEPTH2',
     1       ANDERSON_DEPTH2_ENV,STATUS=DEPTH2_STATUS)
      IF(DEPTH2_STATUS.EQ.0) THEN
        IF(ANDERSON_DEPTH2_ENV(1:1).EQ.'1') THEN
          USE_ANDERSON_DEPTH2=1
          USE_ANDERSON=1
          USE_ANDERSON_PER_RHS=1
        ENDIF
      ENDIF
      BICGSTAB_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_BICGSTAB',
     1       BICGSTAB_ENV,STATUS=BICGSTAB_STATUS)
      IF(BICGSTAB_STATUS.EQ.0) THEN
        IF(BICGSTAB_ENV(1:1).EQ.'1') USE_TREE_BICGSTAB=1
      ENDIF
      BICGSTAB_TOL=1.D-5
      BICGSTAB_TOL_ENV='1.D-5'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_BICGSTAB_TOL',
     1       BICGSTAB_TOL_ENV,STATUS=BICGSTAB_STATUS)
      IF(BICGSTAB_STATUS.EQ.0) THEN
        READ(BICGSTAB_TOL_ENV,*,IOSTAT=INFO2) BICGSTAB_TOL
        IF(INFO2.NE.0) BICGSTAB_TOL=1.D-5
      ENDIF
      BICGSTAB_TOL=MAX(1.D-12,MIN(1.D-1,BICGSTAB_TOL))
      GMRES_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_GMRES',
     1       GMRES_ENV,STATUS=GMRES_STATUS)
      IF(GMRES_STATUS.EQ.0) THEN
        IF(GMRES_ENV(1:1).EQ.'1') USE_TREE_GMRES=1
      ENDIF
      GMRES_RESTART=6
      GMRES_RESTART_ENV='6'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_GMRES_RESTART',
     1       GMRES_RESTART_ENV,STATUS=GMRES_RESTART_STATUS)
      IF(GMRES_RESTART_STATUS.EQ.0) THEN
        READ(GMRES_RESTART_ENV,*,IOSTAT=INFO2) GMRES_RESTART
        IF(INFO2.NE.0) GMRES_RESTART=6
      ENDIF
      GMRES_RESTART=MAX(2,MIN(12,GMRES_RESTART))
      IDR_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_IDR',IDR_ENV,
     1                              STATUS=IDR_STATUS)
      IF(IDR_STATUS.EQ.0) THEN
        IF(IDR_ENV(1:1).EQ.'1') USE_TREE_IDR=1
      ENDIF
      IDR_ORDER=2
      IDR_ORDER_ENV='2'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_IDR_S',
     1       IDR_ORDER_ENV,STATUS=IDR_ORDER_STATUS)
      IF(IDR_ORDER_STATUS.EQ.0) THEN
        READ(IDR_ORDER_ENV,*,IOSTAT=INFO2) IDR_ORDER
        IF(INFO2.NE.0) IDR_ORDER=0
      ENDIF
      TREE_DIAG_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_DIAGNOSTICS',
     1                              TREE_DIAG_ENV,STATUS=DIAG_STATUS)
      IF(DIAG_STATUS.EQ.0) THEN
        IF(TREE_DIAG_ENV(1:1).EQ.'1') USE_TREE_DIAG=1
      ENDIF
      TREE_PROBE_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_PROBE_DIAGNOSTICS',
     1                              TREE_PROBE_ENV,
     2                              STATUS=PROBE_STATUS)
      IF(PROBE_STATUS.EQ.0) THEN
        IF(TREE_PROBE_ENV(1:1).EQ.'1') USE_TREE_PROBE=1
      ENDIF
      PROBE_COUNT=4
      TREE_PROBE_COUNT_ENV='4'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_PROBE_COUNT',
     1                              TREE_PROBE_COUNT_ENV,
     2                              STATUS=PROBE_STATUS)
      IF(PROBE_STATUS.EQ.0) THEN
        READ(TREE_PROBE_COUNT_ENV,*,IOSTAT=INFO2) PROBE_COUNT
        IF(INFO2.NE.0) PROBE_COUNT=4
      ENDIF
      PROBE_COUNT=MIN(4,MAX(1,PROBE_COUNT))
      DO JTYP=1,N_PROT
        NA=NA+NATYP(JTYP)
      ENDDO
      IF(NA.LE.0.OR.N.LE.0.OR.NRHS.LE.0) THEN
        INFO=-1
        RETURN
      ENDIF
      ALLOCATE(STYPE(NA),SNUM(NA),Q(NA),START(NA))
      ALLOCATE(PARENT(NA),VISIT(NA),CHILD(NA))
      ALLOCATE(BEST(NA))
      SITE=0
      POS=1
      DO JTYP=1,N_PROT
        DO JNUM=1,NATYP(JTYP)
          SITE=SITE+1
          STYPE(SITE)=JTYP
          SNUM(SITE)=JNUM
          Q(SITE)=(LMAX(JTYP,JE)+1)*(LMAX(JTYP,JE)+1)
          START(SITE)=POS
          POS=POS+Q(SITE)
        ENDDO
      ENDDO
      IF(POS-1.NE.N.OR.MAXVAL(Q).GT.LINMAX) THEN
        INFO=-2
        GOTO 900
      ENDIF
C
C   Select the geometric tree by default. The optional interaction-weighted
C   tree uses exact pair-block Frobenius strengths as maximum-tree weights.
C   Its extra setup is experimental and is included in end-to-end timings.
C
      IF(TREE_SELECT.EQ.1) THEN
        ALLOCATE(WEIGHT(NA,NA))
        ALLOCATE(DBLOCK1(LINMAX,LINMAX),DBLOCK2(LINMAX,LINMAX))
        WEIGHT=0.D0
        DO I=1,NA
          DO J=1,I-1
            CALL MS_TREE_PAIR_BLOCK(JE,STYPE(I),SNUM(I),
     1           STYPE(J),SNUM(J),DBLOCK1)
            CALL MS_TREE_PAIR_BLOCK(JE,STYPE(J),SNUM(J),
     1           STYPE(I),SNUM(I),DBLOCK2)
            D2=SUM(ABS(DBLOCK1(1:Q(I),1:Q(J)))**2)+
     1         SUM(ABS(DBLOCK2(1:Q(J),1:Q(I)))**2)
            WEIGHT(I,J)=DSQRT(D2)
            WEIGHT(J,I)=WEIGHT(I,J)
          ENDDO
        ENDDO
        DEALLOCATE(DBLOCK1,DBLOCK2)
      ENDIF
C
C   Prim's algorithm selects the spanning tree.
C
      PARENT=0
      VISIT=0
      IF(TREE_SELECT.EQ.0) THEN
        BEST=HUGE(1.D0)
      ELSE
        BEST=-HUGE(1.D0)
      ENDIF
      PARENT(1)=1
      IF(TREE_SELECT.EQ.0) THEN
        BEST(1)=0.D0
      ELSE
        BEST(1)=HUGE(1.D0)
      ENDIF
      DO I=1,NA
        SITE=0
        IF(TREE_SELECT.EQ.0) THEN
          D2=HUGE(1.D0)
          DO J=1,NA
            IF(VISIT(J).EQ.0.AND.BEST(J).LT.D2) THEN
              SITE=J
              D2=BEST(J)
            ENDIF
          ENDDO
        ELSE
          D2=-HUGE(1.D0)
          DO J=1,NA
            IF(VISIT(J).EQ.0.AND.BEST(J).GT.D2) THEN
              SITE=J
              D2=BEST(J)
            ENDIF
          ENDDO
        ENDIF
        IF(SITE.EQ.0) THEN
          INFO=-3
          GOTO 900
        ENDIF
        VISIT(SITE)=I
        DO J=1,NA
          IF(VISIT(J).EQ.0) THEN
            IF(TREE_SELECT.EQ.1) THEN
              D2=WEIGHT(SITE,J)
              IF(D2.GT.BEST(J)) THEN
                BEST(J)=D2
                PARENT(J)=SITE
              ENDIF
            ELSE
            DX=SYM_AT(1,NCORR(SNUM(SITE),STYPE(SITE)))
     1        -SYM_AT(1,NCORR(SNUM(J),STYPE(J)))
            DY=SYM_AT(2,NCORR(SNUM(SITE),STYPE(SITE)))
     1        -SYM_AT(2,NCORR(SNUM(J),STYPE(J)))
            DZ=SYM_AT(3,NCORR(SNUM(SITE),STYPE(SITE)))
     1        -SYM_AT(3,NCORR(SNUM(J),STYPE(J)))
            D2=DX*DX+DY*DY+DZ*DZ
            IF(D2.LT.BEST(J)) THEN
              BEST(J)=D2
              PARENT(J)=SITE
            ENDIF
            ENDIF
          ENDIF
        ENDDO
      ENDDO
      DO I=1,NA
        CHILD(VISIT(I))=I
      ENDDO
      VISIT(1:NA)=CHILD(1:NA)
C
C   EP(:,:,child) is A(parent,child); EC is A(child,parent).
C
      ALLOCATE(EP(LINMAX,LINMAX,NA),EC(LINMAX,LINMAX,NA))
      ALLOCATE(LU(LINMAX,LINMAX,NA),IPIV(LINMAX,NA))
      EP=DCMPLX(0.D0,0.D0)
      EC=DCMPLX(0.D0,0.D0)
      LU=DCMPLX(0.D0,0.D0)
      DO I=1,NA
        QI=Q(I)
        DO J=1,QI
          LU(J,J,I)=DCMPLX(1.D0,0.D0)
        ENDDO
      ENDDO
      DO I=2,NA
        SITE=PARENT(I)
        CALL MS_TREE_PAIR_BLOCK(JE,STYPE(SITE),SNUM(SITE),
     1       STYPE(I),SNUM(I),EP(1,1,I))
        CALL MS_TREE_PAIR_BLOCK(JE,STYPE(I),SNUM(I),
     1       STYPE(SITE),SNUM(SITE),EC(1,1,I))
      ENDDO
C
C   Optional exact Frobenius norms of retained and omitted directed blocks.
C   This adds one full pair-block traversal and is for diagnostics only.
C
      IF(USE_TREE_DIAG.EQ.1) THEN
        TREE_FROB2=0.D0
        OMIT_FROB2=0.D0
        DO I=2,NA
          SITE=PARENT(I)
          QP=Q(SITE)
          QC=Q(I)
          TREE_FROB2=TREE_FROB2+
     1       SUM(ABS(EP(1:QP,1:QC,I))**2)+
     2       SUM(ABS(EC(1:QC,1:QP,I))**2)
        ENDDO
        ALLOCATE(DBLOCK(LINMAX,LINMAX))
        DO I=1,NA
          DO J=1,NA
            IF(I.NE.J.AND.PARENT(I).NE.J.AND.PARENT(J).NE.I) THEN
              CALL MS_TREE_PAIR_BLOCK(JE,STYPE(I),SNUM(I),
     1             STYPE(J),SNUM(J),DBLOCK)
              OMIT_FROB2=OMIT_FROB2+
     1             SUM(ABS(DBLOCK(1:Q(I),1:Q(J)))**2)
            ENDIF
          ENDDO
        ENDDO
        DEALLOCATE(DBLOCK)
        TOTAL_FROB2=TREE_FROB2+OMIT_FROB2
        WRITE(6,*) 'TREE_BLOCK_NORMS',DSQRT(TREE_FROB2),
     1       DSQRT(OMIT_FROB2),DSQRT(TOTAL_FROB2),
     2       DSQRT(TREE_FROB2/MAX(TOTAL_FROB2,1.D-300)),
     3       DSQRT(OMIT_FROB2/MAX(TOTAL_FROB2,1.D-300))
      ENDIF
C
C   Eliminate leaves toward the root, factoring each diagonal Schur block.
C
      ALLOCATE(TMP(LINMAX,LINMAX))
      DO K=NA,2,-1
        I=VISIT(K)
        QI=Q(I)
        DO J=2,NA
          IF(PARENT(J).EQ.I) THEN
            QC=Q(J)
            QP=QI
            TMP(1:QC,1:QP)=EC(1:QC,1:QP,J)
            CALL ZGETRS('N',QC,QP,LU(1,1,J),LINMAX,
     1                  IPIV(1,J),TMP,LINMAX,INFO2)
            IF(INFO2.NE.0) THEN
              INFO=-10-INFO2
              GOTO 900
            ENDIF
            DO T=1,QP
              DO POS=1,QP
              DO L=1,QC
                  LU(POS,T,I)=LU(POS,T,I)-
     1              EP(POS,L,J)*TMP(L,T)
                ENDDO
              ENDDO
            ENDDO
          ENDIF
        ENDDO
        CALL ZGETRF(QI,QI,LU(1,1,I),LINMAX,IPIV(1,I),INFO2)
        IF(INFO2.NE.0) THEN
          INFO=-20-INFO2
          GOTO 900
        ENDIF
      ENDDO
      CALL ZGETRF(Q(1),Q(1),LU(1,1,1),LINMAX,IPIV(1,1),INFO2)
      IF(INFO2.NE.0) THEN
        INFO=-30-INFO2
        GOTO 900
      ENDIF
C
C   Probe the tree-preconditioned omitted interaction on fixed vectors.
C   This is a diagnostic, not an operator-norm or PED-error bound.
C
      IF(USE_TREE_PROBE.EQ.1) THEN
        CALL MS_TREE_PROBE_ACTION(JE,N,NA,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,PROBE_COUNT)
      ENDIF
C
C   x0 = inverse(tree) b.
C
      CALL SYSTEM_CLOCK(TC1,TCR)
      NMAX=LINMAX*NATCLU_M
      ALLOCATE(BSRC(NMAX,NRHS),FULL(NMAX,NRHS))
      BSRC=DCMPLX(0.D0,0.D0)
      BSRC(1:N,1:NRHS)=B(1:N,1:NRHS)
      IF(USE_TREE_BICGSTAB.EQ.1.OR.USE_TREE_IDR.EQ.1.OR.
     1   USE_TREE_GMRES.EQ.1) THEN
        IF(USE_TREE_BICGSTAB+USE_TREE_IDR+USE_TREE_GMRES.GT.1) THEN
          INFO=-84
          GOTO 900
        ENDIF
        IF(USE_TREE_GMRES.EQ.1) THEN
          CALL MS_TREE_GMRES(JE,N,NA,NRHS,Q,START,PARENT,VISIT,
     1         LU,IPIV,EP,EC,BSRC,B,ORDER,BICGSTAB_TOL,
     2         GMRES_RESTART,BICGSTAB_INFO)
          IF(BICGSTAB_INFO.NE.0) THEN
            INFO=BICGSTAB_INFO
            GOTO 900
          ENDIF
        ELSEIF(USE_TREE_IDR.EQ.1) THEN
          IF(IDR_ORDER.NE.2.AND.IDR_ORDER.NE.4) THEN
            INFO=-85
            GOTO 900
          ENDIF
          CALL MS_TREE_IDRS(JE,N,NA,NRHS,Q,START,PARENT,VISIT,
     1         LU,IPIV,EP,EC,BSRC,B,ORDER,BICGSTAB_TOL,IDR_ORDER,
     2         IDR_INFO)
          IF(IDR_INFO.NE.0) THEN
            INFO=IDR_INFO
            GOTO 900
          ENDIF
        ELSE
          CALL MS_TREE_BICGSTAB(JE,N,NA,NRHS,Q,START,PARENT,VISIT,
     1         LU,IPIV,EP,EC,BSRC,B,ORDER,BICGSTAB_TOL,
     2         BICGSTAB_INFO)
          IF(BICGSTAB_INFO.NE.0) THEN
C           Fallback level 1: restarted tree-GMRES on the same system.
C           BSRC still holds the untouched right-hand sides.
            GMRES_ENV=' '
            CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_FALLBACK_GMRES',
     1                                    GMRES_ENV,STATUS=GMRES_STATUS)
            IF(GMRES_STATUS.EQ.0.AND.GMRES_ENV(1:1).EQ.'0') THEN
              INFO=BICGSTAB_INFO
              GOTO 900
            ENDIF
            WRITE(6,*) 'MSSPEC_SOLVER_STATUS je,bicgstab_info,',
     1                 'fallback=',JE,BICGSTAB_INFO,'tree_gmres'
            CALL MS_TREE_GMRES(JE,N,NA,NRHS,Q,START,PARENT,VISIT,
     1           LU,IPIV,EP,EC,BSRC,B,MAX(2*ORDER,24),BICGSTAB_TOL,
     2           GMRES_RESTART,IDR_INFO)
            IF(IDR_INFO.NE.0) THEN
              WRITE(6,*) 'MSSPEC_SOLVER_STATUS je,gmres_info=',
     1                   JE,IDR_INFO
              INFO=BICGSTAB_INFO
              GOTO 900
            ENDIF
            WRITE(6,*) 'MSSPEC_SOLVER_STATUS je,recovered_by=',JE,
     1                 'tree_gmres'
          ENDIF
        ENDIF
        GOTO 880
      ENDIF
      ALLOCATE(X(NMAX,NRHS),TREE(NMAX,NRHS),WORK(NMAX,NRHS))
      IF(USE_ANDERSON.EQ.1) THEN
        ALLOCATE(RPREV(NMAX,NRHS),FPREV(NMAX,NRHS))
        RPREV=DCMPLX(0.D0,0.D0)
        FPREV=DCMPLX(0.D0,0.D0)
        IF(USE_ANDERSON_DEPTH2.EQ.1) THEN
          ALLOCATE(RPREV2(NMAX,NRHS),FPREV2(NMAX,NRHS))
          RPREV2=DCMPLX(0.D0,0.D0)
          FPREV2=DCMPLX(0.D0,0.D0)
        ENDIF
      ENDIF
      X=BSRC
      CALL MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1     LU,IPIV,EP,EC,X,INFO)
      IF(INFO.NE.0) GOTO 900
C
C   Each correction uses the exact production A action; only its tree part
C   is stored. This costs matrix-free A actions, not dense matrix storage.
C
      DO NR=1,ORDER
        FULL=DCMPLX(0.D0,0.D0)
        CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,FULL)
        TREE=X
        DO I=2,NA
          SITE=PARENT(I)
          QP=Q(SITE)
          QC=Q(I)
          DO T=1,NRHS
            DO J=1,QP
              DO K=1,QC
                TREE(START(SITE)+J-1,T)=
     1             TREE(START(SITE)+J-1,T)+
     2             EP(J,K,I)*X(START(I)+K-1,T)
              ENDDO
            ENDDO
            DO J=1,QC
              DO K=1,QP
                TREE(START(I)+J-1,T)=TREE(START(I)+J-1,T)+
     1             EC(J,K,I)*X(START(SITE)+K-1,T)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        WORK=BSRC-(FULL-TREE)
        CALL MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,WORK,INFO)
        IF(INFO.NE.0) GOTO 900
        IF(USE_ANDERSON.EQ.1) THEN
          FULL=WORK-X
          IF(USE_ANDERSON_DEPTH2.EQ.1.AND.HAVE_PREV.GE.2) THEN
            DO T=1,NRHS
              H11=0.D0
              H22=0.D0
              H12=DCMPLX(0.D0,0.D0)
              BETA1=DCMPLX(0.D0,0.D0)
              BETA2=DCMPLX(0.D0,0.D0)
              DO I=1,N
                DIFF1=RPREV2(I,T)-FULL(I,T)
                DIFF2=RPREV(I,T)-FULL(I,T)
                H11=H11+ABS(DIFF1)**2
                H22=H22+ABS(DIFF2)**2
                H12=H12+CONJG(DIFF1)*DIFF2
                BETA1=BETA1+CONJG(DIFF1)*FULL(I,T)
                BETA2=BETA2+CONJG(DIFF2)*FULL(I,T)
              ENDDO
              DET=H11*H22-ABS(H12)**2
              IF(DET.GT.1.D-12*H11*H22) THEN
                GAMMA1=-(H22*BETA1-H12*BETA2)/DET
                GAMMA2=-(-CONJG(H12)*BETA1+H11*BETA2)/DET
              ELSE
                GAMMA1=DCMPLX(0.D0,0.D0)
                GAMMA2=DCMPLX(0.D0,0.D0)
              ENDIF
              IF(ABS(GAMMA1)+ABS(GAMMA2).LE.2.D0) THEN
                X(1:N,T)=GAMMA1*FPREV2(1:N,T)+
     1            GAMMA2*FPREV(1:N,T)+
     2            (DCMPLX(1.D0,0.D0)-GAMMA1-GAMMA2)*WORK(1:N,T)
              ELSE
                TREE(1:N,T)=RPREV(1:N,T)-FULL(1:N,T)
                DENOMINATOR=SUM(ABS(TREE(1:N,T))**2)
                NUMERATOR=SUM(CONJG(TREE(1:N,T))*FULL(1:N,T))
                GAMMA(T)=DCMPLX(0.D0,0.D0)
                IF(DENOMINATOR.GT.1.D-280)
     1              GAMMA(T)=-NUMERATOR/DENOMINATOR
                IF(ABS(GAMMA(T)).GT.2.D0)
     1              GAMMA(T)=DCMPLX(0.D0,0.D0)
                X(1:N,T)=GAMMA(T)*FPREV(1:N,T)+
     1            (DCMPLX(1.D0,0.D0)-GAMMA(T))*WORK(1:N,T)
              ENDIF
            ENDDO
          ELSEIF(HAVE_PREV.GE.1.AND.
     1           USE_ANDERSON_PER_RHS.EQ.1) THEN
            DO T=1,NRHS
              TREE(1:N,T)=RPREV(1:N,T)-FULL(1:N,T)
              DENOMINATOR=SUM(ABS(TREE(1:N,T))**2)
              NUMERATOR=SUM(CONJG(TREE(1:N,T))*FULL(1:N,T))
              GAMMA(T)=DCMPLX(0.D0,0.D0)
              IF(DENOMINATOR.GT.1.D-280) THEN
                GAMMA(T)=-NUMERATOR/DENOMINATOR
              ENDIF
C             Reject an unstable extrapolation for this RHS only.
              IF(ABS(GAMMA(T)).GT.2.D0)
     1            GAMMA(T)=DCMPLX(0.D0,0.D0)
              X(1:N,T)=GAMMA(T)*FPREV(1:N,T)+
     1            (DCMPLX(1.D0,0.D0)-GAMMA(T))*WORK(1:N,T)
            ENDDO
          ELSEIF(HAVE_PREV.GE.1) THEN
            TREE=RPREV-FULL
            DENOMINATOR=SUM(ABS(TREE(1:N,1:NRHS))**2)
            NUMERATOR=SUM(CONJG(TREE(1:N,1:NRHS))*
     1                    FULL(1:N,1:NRHS))
            GAMMA(1)=DCMPLX(0.D0,0.D0)
            IF(DENOMINATOR.GT.1.D-280) THEN
              GAMMA(1)=-NUMERATOR/DENOMINATOR
            ENDIF
C           Safeguard the scalar Anderson step against large extrapolations.
            IF(ABS(GAMMA(1)).GT.2.D0)
     1          GAMMA(1)=DCMPLX(0.D0,0.D0)
            X=GAMMA(1)*FPREV+
     1          (DCMPLX(1.D0,0.D0)-GAMMA(1))*WORK
          ELSE
            X=WORK
          ENDIF
          IF(USE_ANDERSON_DEPTH2.EQ.1.AND.HAVE_PREV.GE.1) THEN
            RPREV2=RPREV
            FPREV2=FPREV
          ENDIF
          RPREV=FULL
          FPREV=WORK
          HAVE_PREV=MIN(2,HAVE_PREV+1)
        ELSE
          X=WORK
        ENDIF
      ENDDO
      B(1:N,1:NRHS)=X(1:N,1:NRHS)
C
C   Report true full-system residual for reproducibility.
C
  880 CONTINUE
      CALL SYSTEM_CLOCK(TC2,TCR)
      WRITE(6,*) 'MSSPEC_TIMING je,tree_setup_s,solve_s,n,na=',JE,
     1     DBLE(TC1-TC0)/DBLE(TCR),DBLE(TC2-TC1)/DBLE(TCR),N,NA
C   The extra full-operator matvec is opt-in (MSSPEC_TREE_VERIFY=1 or
C   MSSPEC_TREE_DIAGNOSTICS=1); the Krylov stopping test already
C   certifies the preconditioned residual.
      VERIFY_RES=USE_TREE_DIAG
      GMRES_ENV=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_VERIFY',GMRES_ENV,
     1                              STATUS=GMRES_STATUS)
      IF(GMRES_STATUS.EQ.0.AND.GMRES_ENV(1:1).EQ.'1') VERIFY_RES=1
      IF(VERIFY_RES.EQ.1) THEN
      FULL=DCMPLX(0.D0,0.D0)
      CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,B,FULL)
      DO T=1,NRHS
        DX=DSQRT(SUM(ABS(FULL(1:N,T)-BSRC(1:N,T))**2))
        DY=DSQRT(SUM(ABS(BSRC(1:N,T))**2))
        WRITE(6,*) 'TREE_SERIES order,rhs,res=',ORDER,T,
     1             DX/MAX(DY,1.D-300)
      ENDDO
      ENDIF
  900 CONTINUE
      IF(ALLOCATED(X)) DEALLOCATE(X)
      IF(ALLOCATED(BSRC)) DEALLOCATE(BSRC)
      IF(ALLOCATED(FULL)) DEALLOCATE(FULL)
      IF(ALLOCATED(TREE)) DEALLOCATE(TREE)
      IF(ALLOCATED(WORK)) DEALLOCATE(WORK)
      IF(ALLOCATED(RPREV)) DEALLOCATE(RPREV,FPREV)
      IF(ALLOCATED(RPREV2)) DEALLOCATE(RPREV2,FPREV2)
      IF(ALLOCATED(EP)) DEALLOCATE(EP,EC,LU,IPIV,TMP)
      IF(ALLOCATED(STYPE)) DEALLOCATE(STYPE,SNUM,Q,START,
     1                                 PARENT,VISIT,CHILD,BEST)
      IF(ALLOCATED(WEIGHT)) DEALLOCATE(WEIGHT)
      RETURN
      END

C=======================================================================
C
C     Short-recurrence IDR(s)-biortho for s=2 or 4.
      SUBROUTINE MS_TREE_IDRS(JE,N,NA,NRHS,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,RHS,XOUT,MAXIT,TOL,IDR_S,INFO)
C
C   IDR(s)-biortho on the left-preconditioned system M**(-1) A x =
C   M**(-1) b. M is the exact block-tree factorization. A is applied
C   by the streamed production operator; no dense matrix is assembled.
C
      USE DIM_MOD
      INTEGER JE,N,NA,NRHS,Q(NA),START(NA),PARENT(NA),VISIT(NA)
      INTEGER MAXIT,IDR_S,INFO,IPIV(LINMAX,NA)
      INTEGER NMAX,IRHS,I,J,K,ITER,NACTIVE,INFO2,IDX
      INTEGER, ALLOCATABLE :: ACTIVE(:),ACTIVE_INDEX(:),ITER_RHS(:)
      COMPLEX*16 LU(LINMAX,LINMAX,NA),EP(LINMAX,LINMAX,NA)
      COMPLEX*16 EC(LINMAX,LINMAX,NA)
      COMPLEX*16 RHS(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16 XOUT(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16, ALLOCATABLE :: P(:,:),G(:,:,:),U(:,:,:)
      COMPLEX*16, ALLOCATABLE :: R(:,:),BPRE(:,:),XSOL(:,:)
      COMPLEX*16, ALLOCATABLE :: F(:,:),COEF(:,:),VEC(:,:)
      COMPLEX*16, ALLOCATABLE :: UNEW(:,:),PACK(:,:),FULL(:,:)
      COMPLEX*16, ALLOCATABLE :: M(:,:,:),OMEGA(:)
      REAL*8, ALLOCATABLE :: BNORM(:)
      COMPLEX*16 ALPHA,BETA,NUM
      REAL*8 TOL,RNORM,ZNORM,DEN,ANORM,ANGLE
      LOGICAL ALLDONE
C
      INFO=0
      NMAX=LINMAX*NATCLU_M
      ALLOCATE(P(N,IDR_S),G(N,IDR_S,NRHS),U(N,IDR_S,NRHS))
      ALLOCATE(R(N,NRHS),BPRE(NMAX,NRHS),XSOL(N,NRHS))
      ALLOCATE(F(IDR_S,NRHS),COEF(IDR_S,NRHS))
      ALLOCATE(VEC(N,NRHS),UNEW(N,NRHS))
      ALLOCATE(PACK(NMAX,NRHS),FULL(NMAX,NRHS))
      ALLOCATE(M(IDR_S,IDR_S,NRHS),OMEGA(NRHS),BNORM(NRHS))
      ALLOCATE(ACTIVE(NRHS),ACTIVE_INDEX(NRHS),ITER_RHS(NRHS))
C
C     Deterministic complex shadow vectors, orthonormalized by MGS.
      DO J=1,IDR_S
        DO I=1,N
          ANGLE=0.7548776662466927D0*DBLE(I*J)+
     1          0.324717957244746D0*DBLE(J*J)
          P(I,J)=DCMPLX(DSIN(ANGLE),DCOS(ANGLE))
        ENDDO
        DO I=1,J-1
          ALPHA=SUM(CONJG(P(:,I))*P(:,J))
          P(:,J)=P(:,J)-ALPHA*P(:,I)
        ENDDO
        ZNORM=DSQRT(SUM(ABS(P(:,J))**2))
        IF(ZNORM.LE.1.D-12) THEN
          INFO=-120-J
          GOTO 990
        ENDIF
        P(:,J)=P(:,J)/ZNORM
      ENDDO
C
C     Left-precondition the source once; start at x=0, r=M**(-1)b.
      BPRE=DCMPLX(0.D0,0.D0)
      BPRE(1:N,1:NRHS)=RHS(1:N,1:NRHS)
      CALL MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1     LU,IPIV,EP,EC,BPRE,INFO2)
      IF(INFO2.NE.0) THEN
        INFO=INFO2
        GOTO 990
      ENDIF
      R=BPRE(1:N,1:NRHS)
      XSOL=DCMPLX(0.D0,0.D0)
      G=DCMPLX(0.D0,0.D0)
      U=DCMPLX(0.D0,0.D0)
      M=DCMPLX(0.D0,0.D0)
      DO IRHS=1,NRHS
        DO I=1,IDR_S
          M(I,I,IRHS)=DCMPLX(1.D0,0.D0)
        ENDDO
        BNORM(IRHS)=DSQRT(SUM(ABS(R(:,IRHS))**2))
        RNORM=BNORM(IRHS)
        ACTIVE(IRHS)=1
        ITER_RHS(IRHS)=0
        OMEGA(IRHS)=DCMPLX(1.D0,0.D0)
        IF(BNORM(IRHS).LE.1.D-280) ACTIVE(IRHS)=0
      ENDDO
      ITER=0
C
C     Each IDR update uses one streamed action. The residual-reduction
C     step follows every pair of biorthogonal updates.
      DO WHILE(ITER.LT.MAXIT)
        F=DCMPLX(0.D0,0.D0)
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) THEN
            DO I=1,IDR_S
              F(I,IRHS)=SUM(CONJG(P(:,I))*R(:,IRHS))
            ENDDO
          ENDIF
        ENDDO
        DO K=1,IDR_S
          IF(ITER.GE.MAXIT) EXIT
          COEF=DCMPLX(0.D0,0.D0)
          VEC=DCMPLX(0.D0,0.D0)
          UNEW=DCMPLX(0.D0,0.D0)
          NACTIVE=0
          DO IRHS=1,NRHS
            IF(ACTIVE(IRHS).EQ.1) THEN
              DO I=K,IDR_S
                NUM=F(I,IRHS)
                DO J=K,I-1
                  NUM=NUM-M(I,J,IRHS)*COEF(J,IRHS)
                ENDDO
                IF(ABS(M(I,I,IRHS)).LE.1.D-280) THEN
                  INFO=-130-IRHS
                  GOTO 990
                ENDIF
                COEF(I,IRHS)=NUM/M(I,I,IRHS)
              ENDDO
              VEC(:,IRHS)=R(:,IRHS)
              DO I=K,IDR_S
                VEC(:,IRHS)=VEC(:,IRHS)-
     1                     COEF(I,IRHS)*G(:,I,IRHS)
                UNEW(:,IRHS)=UNEW(:,IRHS)+
     1                       COEF(I,IRHS)*U(:,I,IRHS)
              ENDDO
              UNEW(:,IRHS)=UNEW(:,IRHS)+OMEGA(IRHS)*VEC(:,IRHS)
              NACTIVE=NACTIVE+1
              ACTIVE_INDEX(NACTIVE)=IRHS
              PACK(1:N,NACTIVE)=UNEW(:,IRHS)
            ENDIF
          ENDDO
          IF(NACTIVE.EQ.0) GOTO 800
          PACK(N+1:NMAX,1:NACTIVE)=DCMPLX(0.D0,0.D0)
          FULL=DCMPLX(0.D0,0.D0)
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NACTIVE,PACK,FULL)
          CALL MS_TREE_SOLVE(NA,NACTIVE,Q,START,PARENT,VISIT,
     1         LU,IPIV,EP,EC,FULL,INFO2)
          IF(INFO2.NE.0) THEN
            INFO=INFO2
            GOTO 990
          ENDIF
          DO IDX=1,NACTIVE
            IRHS=ACTIVE_INDEX(IDX)
            G(:,K,IRHS)=FULL(1:N,IDX)
            U(:,K,IRHS)=UNEW(:,IRHS)
            DO I=1,K-1
              IF(ABS(M(I,I,IRHS)).LE.1.D-280) THEN
                INFO=-140-IRHS
                GOTO 990
              ENDIF
              ALPHA=SUM(CONJG(P(:,I))*G(:,K,IRHS))/M(I,I,IRHS)
              G(:,K,IRHS)=G(:,K,IRHS)-ALPHA*G(:,I,IRHS)
              U(:,K,IRHS)=U(:,K,IRHS)-ALPHA*U(:,I,IRHS)
            ENDDO
            DO I=K,IDR_S
              M(I,K,IRHS)=SUM(CONJG(P(:,I))*G(:,K,IRHS))
            ENDDO
            IF(ABS(M(K,K,IRHS)).LE.1.D-280) THEN
              INFO=-150-IRHS
              GOTO 990
            ENDIF
            BETA=F(K,IRHS)/M(K,K,IRHS)
            R(:,IRHS)=R(:,IRHS)-BETA*G(:,K,IRHS)
            XSOL(:,IRHS)=XSOL(:,IRHS)+BETA*U(:,K,IRHS)
            DO I=1,K
              F(I,IRHS)=DCMPLX(0.D0,0.D0)
            ENDDO
            DO I=K+1,IDR_S
              F(I,IRHS)=F(I,IRHS)-BETA*M(I,K,IRHS)
            ENDDO
            RNORM=DSQRT(SUM(ABS(R(:,IRHS))**2))
            IF(RNORM.LE.TOL*MAX(BNORM(IRHS),1.D-280)) THEN
              ACTIVE(IRHS)=0
              ITER_RHS(IRHS)=ITER+1
            ENDIF
          ENDDO
          ITER=ITER+1
          DO IRHS=1,NRHS
            IF(ACTIVE(IRHS).EQ.1) ITER_RHS(IRHS)=ITER
          ENDDO
        ENDDO
        ALLDONE=.TRUE.
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) ALLDONE=.FALSE.
        ENDDO
        IF(ALLDONE.OR.ITER.GE.MAXIT) EXIT
C
C       Enter the next Sonneveld space using a minimum-residual step.
        VEC=DCMPLX(0.D0,0.D0)
        NACTIVE=0
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) THEN
            NACTIVE=NACTIVE+1
            ACTIVE_INDEX(NACTIVE)=IRHS
            PACK(1:N,NACTIVE)=R(:,IRHS)
            VEC(:,IRHS)=R(:,IRHS)
          ENDIF
        ENDDO
        PACK(N+1:NMAX,1:NACTIVE)=DCMPLX(0.D0,0.D0)
        FULL=DCMPLX(0.D0,0.D0)
        CALL MS_MATRIX_ACTION_BLOCK(JE,N,NACTIVE,PACK,FULL)
        CALL MS_TREE_SOLVE(NA,NACTIVE,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,FULL,INFO2)
        IF(INFO2.NE.0) THEN
          INFO=INFO2
          GOTO 990
        ENDIF
        DO IDX=1,NACTIVE
          IRHS=ACTIVE_INDEX(IDX)
          DEN=SUM(ABS(FULL(1:N,IDX))**2)
          IF(DEN.LE.1.D-280) THEN
            INFO=-160-IRHS
            GOTO 990
          ENDIF
          OMEGA(IRHS)=SUM(CONJG(FULL(1:N,IDX))*VEC(:,IRHS))/DEN
          XSOL(:,IRHS)=XSOL(:,IRHS)+OMEGA(IRHS)*VEC(:,IRHS)
          R(:,IRHS)=VEC(:,IRHS)-OMEGA(IRHS)*FULL(1:N,IDX)
          RNORM=DSQRT(SUM(ABS(R(:,IRHS))**2))
          IF(RNORM.LE.TOL*MAX(BNORM(IRHS),1.D-280)) THEN
            ACTIVE(IRHS)=0
          ENDIF
        ENDDO
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) ITER_RHS(IRHS)=ITER
        ENDDO
      ENDDO
  800 CONTINUE
      DO IRHS=1,NRHS
        RNORM=DSQRT(SUM(ABS(R(:,IRHS))**2))
        IF(ACTIVE(IRHS).EQ.1) THEN
          ITER_RHS(IRHS)=MAXIT
          WRITE(6,*) 'TREE_IDR_MAXIT rhs,res,tol=',IRHS,
     1         RNORM/MAX(BNORM(IRHS),1.D-280),TOL
          INFO=-170-IRHS
        ENDIF
        WRITE(6,*) 'TREE_IDR iterations,residual,rhs=',
     1       ITER_RHS(IRHS),RNORM/MAX(BNORM(IRHS),1.D-280),IRHS
      ENDDO
      XOUT=DCMPLX(0.D0,0.D0)
      XOUT(1:N,1:NRHS)=XSOL
  990 CONTINUE
      DEALLOCATE(P,G,U,R,BPRE,XSOL,F,COEF,VEC,UNEW,PACK,FULL)
      DEALLOCATE(M,OMEGA,BNORM,ACTIVE,ACTIVE_INDEX,ITER_RHS)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_TREE_BICGSTAB(JE,N,NA,NRHS,Q,START,PARENT,
     1       VISIT,LU,IPIV,EP,EC,RHS,X,MAXIT,TOL,INFO)
C
C   Left-preconditioned BiCGSTAB for A x = b, with the exact block-tree
C   factorization as the preconditioner. The full matrix is never formed.
C
      USE DIM_MOD
      INTEGER JE,N,NA,NRHS,Q(NA),START(NA),PARENT(NA),VISIT(NA)
      INTEGER MAXIT,INFO,IPIV(LINMAX,NA),ITER,IRHS,INFO2
      INTEGER NACTIVE,J
      INTEGER, ALLOCATABLE :: ACTIVE(:),ITER_RHS(:)
      INTEGER, ALLOCATABLE :: ACTIVE_INDEX(:)
      COMPLEX*16 LU(LINMAX,LINMAX,NA),EP(LINMAX,LINMAX,NA)
      COMPLEX*16 EC(LINMAX,LINMAX,NA)
      COMPLEX*16 RHS(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16 X(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16, ALLOCATABLE :: R(:,:),RHAT(:,:),P(:,:),V(:,:)
      COMPLEX*16, ALLOCATABLE :: S(:,:),T(:,:),WORK(:,:),BPRE(:,:)
      COMPLEX*16, ALLOCATABLE :: PACK(:,:)
      COMPLEX*16, ALLOCATABLE, SAVE :: XPREV(:,:)
      COMPLEX*16, ALLOCATABLE :: RHO(:),RHOOLD(:),ALPHA(:),OMEGA(:)
      COMPLEX*16 BETA
      REAL*8 TOL,RNORM,SNORM,SMALL,WARM_RESID
      REAL*8 WARM_LIMIT
      REAL*8, ALLOCATABLE :: BNORMS(:)
      CHARACTER*1 MEMPROF
      CHARACTER*1 RECYCLE_ENV
      CHARACTER*1 INEXACT_ENV
      CHARACTER*8 TREE_ITER_ENV
      INTEGER TREE_ITER_LOG,TREE_ITER_STAT,IA,IS,IE
      CHARACTER*8 TREE_LINK_ENV
      CHARACTER*32 TREE_RMAX_ENV
      INTEGER TREE_LINK_LOG,TREE_LINK_STAT,TREE_RMAX_STAT
      INTEGER TREE_NOSTOP
      CHARACTER*1 NOSTOP_ENV
      REAL*8 RMAXL
      INTEGER NLINK
      INTEGER, ALLOCATABLE :: LKI(:),LKJ(:)
      REAL*8, ALLOCATABLE :: LKD(:)
      COMPLEX*16, ALLOCATABLE :: LKB(:,:,:)
      INTERFACE
        SUBROUTINE MS_TREE_LINK_SETUP(JE,NA,RMAXL,NLINK,LKI,LKJ,LKD,
     1             LKB)
          INTEGER JE,NA,NLINK
          REAL*8 RMAXL
          INTEGER, ALLOCATABLE :: LKI(:),LKJ(:)
          REAL*8, ALLOCATABLE :: LKD(:)
          COMPLEX*16, ALLOCATABLE :: LKB(:,:,:)
        END SUBROUTINE MS_TREE_LINK_SETUP
      END INTERFACE
      CHARACTER*1 TRUE_RESID_ENV
      INTEGER, SAVE :: PREV_N=0,PREV_NRHS=0,PREV_JE=0
      INTEGER RECYCLE_ENERGY,RECYCLE_USED,ENV_STATUS
      INTEGER ALLOW_INEXACT,INEXACT_STATUS
      INTEGER TRUE_RESID_DIAG,TRUE_RESID_STATUS
      INFO=0
      SMALL=1.D-280
      WARM_LIMIT=0.2D0
      RECYCLE_ENERGY=0
      RECYCLE_USED=0
      RECYCLE_ENV='0'
      ALLOW_INEXACT=0
      INEXACT_ENV='0'
      TRUE_RESID_DIAG=0
      TRUE_RESID_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_ENERGY_WARMSTART',
     1                              RECYCLE_ENV,STATUS=ENV_STATUS)
      IF(ENV_STATUS.EQ.0.AND.RECYCLE_ENV.EQ.'1')
     1    RECYCLE_ENERGY=1
      CALL GET_ENVIRONMENT_VARIABLE(
     1     'MSSPEC_TREE_BICGSTAB_ALLOW_INEXACT',INEXACT_ENV,
     2     STATUS=INEXACT_STATUS)
      IF(INEXACT_STATUS.EQ.0.AND.INEXACT_ENV.EQ.'1')
     1    ALLOW_INEXACT=1
      CALL GET_ENVIRONMENT_VARIABLE(
     1     'MSSPEC_TREE_BICGSTAB_UNPRECONDITIONED_RESID',
     2     TRUE_RESID_ENV,STATUS=TRUE_RESID_STATUS)
      IF(TRUE_RESID_STATUS.EQ.0.AND.TRUE_RESID_ENV.EQ.'1')
     1    TRUE_RESID_DIAG=1
      IF(JE.EQ.1) PREV_JE=0
      IF(ALLOCATED(XPREV)) THEN
        IF(PREV_N.NE.N.OR.PREV_NRHS.NE.NRHS) THEN
          DEALLOCATE(XPREV)
          PREV_N=0
          PREV_NRHS=0
          PREV_JE=0
        ENDIF
      ENDIF
      ALLOCATE(R(N,NRHS))
      ALLOCATE(RHAT(N,NRHS))
      ALLOCATE(P(N,NRHS))
      ALLOCATE(V(N,NRHS))
      ALLOCATE(S(N,NRHS))
      ALLOCATE(T(N,NRHS))
      ALLOCATE(WORK(LINMAX*NATCLU_M,NRHS))
      ALLOCATE(PACK(LINMAX*NATCLU_M,NRHS))
      ALLOCATE(BPRE(LINMAX*NATCLU_M,NRHS))
      ALLOCATE(RHO(NRHS),RHOOLD(NRHS),ALPHA(NRHS),OMEGA(NRHS))
      ALLOCATE(ACTIVE(NRHS),ITER_RHS(NRHS),BNORMS(NRHS))
      ALLOCATE(ACTIVE_INDEX(NRHS))
      MEMPROF='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_MEMORY_PROFILE',
     1                              MEMPROF)
      IF(MEMPROF(1:1).EQ.'1') THEN
        WRITE(6,*) 'TREE_BICGSTAB_ACTIVE_WORKSPACE_N_NMAX_RHS=',
     1       N,LINMAX*NATCLU_M,NRHS
        WRITE(6,*) 'TREE_BICGSTAB_SCRATCH_SAVING_MIB=',
     1       6.D0*DBLE(LINMAX*NATCLU_M-N)*DBLE(NRHS)*16.D0/
     2       1048576.D0
      ENDIF
      BPRE=RHS
      CALL MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1     LU,IPIV,EP,EC,BPRE,INFO2)
      IF(INFO2.NE.0) THEN
        INFO=INFO2
        GOTO 990
      ENDIF
      X=BPRE
      IF(RECYCLE_ENERGY.EQ.1.AND.JE.GT.1.AND.
     1   PREV_JE.EQ.JE-1.AND.ALLOCATED(XPREV)) THEN
        X(1:N,1:NRHS)=XPREV(1:N,1:NRHS)
        RECYCLE_USED=1
      ENDIF
      CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,WORK)
      CALL MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1     LU,IPIV,EP,EC,WORK,INFO2)
      IF(INFO2.NE.0) THEN
        INFO=INFO2
        GOTO 990
      ENDIF
      R=BPRE(1:N,1:NRHS)-WORK(1:N,1:NRHS)
      WARM_RESID=0.D0
      IF(RECYCLE_USED.EQ.1) THEN
        DO IRHS=1,NRHS
          RNORM=DSQRT(SUM(ABS(R(1:N,IRHS))**2))
          WARM_RESID=MAX(WARM_RESID,
     1         RNORM/MAX(DSQRT(SUM(ABS(BPRE(1:N,IRHS))**2)),
     2         SMALL))
        ENDDO
C       Adjacent-energy pilot supports only a conservative residual gate.
        IF(WARM_RESID.GT.WARM_LIMIT) THEN
          RECYCLE_USED=0
          X=BPRE
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,WORK)
          CALL MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1         LU,IPIV,EP,EC,WORK,INFO2)
          IF(INFO2.NE.0) THEN
            INFO=INFO2
            GOTO 990
          ENDIF
          R=BPRE(1:N,1:NRHS)-WORK(1:N,1:NRHS)
        ENDIF
      ENDIF
      WRITE(6,*) 'TREE_BICGSTAB energy warm start,used,res=',
     1           JE,RECYCLE_USED,WARM_RESID
      RHAT=R
      P=DCMPLX(0.D0,0.D0)
      V=DCMPLX(0.D0,0.D0)
      RHOOLD=DCMPLX(1.D0,0.D0)
      ALPHA=DCMPLX(1.D0,0.D0)
      OMEGA=DCMPLX(1.D0,0.D0)
      ACTIVE=1
      ITER_RHS=0
      DO IRHS=1,NRHS
        BNORMS(IRHS)=DSQRT(SUM(ABS(BPRE(1:N,IRHS))**2))
        RNORM=DSQRT(SUM(ABS(R(1:N,IRHS))**2))
        IF(BNORMS(IRHS).LE.SMALL.OR.
     1       RNORM.LE.TOL*BNORMS(IRHS)) ACTIVE(IRHS)=0
      ENDDO
C     Per-iteration log for animation, enabled by MSSPEC_TREE_ITER_LOG=1
      TREE_ITER_LOG=0
      TREE_ITER_ENV=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_ITER_LOG',
     1     TREE_ITER_ENV,STATUS=TREE_ITER_STAT)
      IF(TREE_ITER_ENV(1:1).EQ.'1') TREE_ITER_LOG=1
C     Per-link bounce flux for the link animation, MSSPEC_TREE_LINK_LOG=1
      TREE_LINK_LOG=0
      TREE_LINK_ENV=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_LINK_LOG',
     1     TREE_LINK_ENV,STATUS=TREE_LINK_STAT)
      IF(TREE_LINK_ENV(1:1).EQ.'1') TREE_LINK_LOG=1
C     Diagnostic only: MSSPEC_TREE_NOSTOP=1 keeps iterating past convergence
C     (up to the iteration cap), so the logs cover every iteration
      TREE_NOSTOP=0
      NOSTOP_ENV=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_NOSTOP',NOSTOP_ENV)
      IF(NOSTOP_ENV.EQ.'1') TREE_NOSTOP=1
C     Links longer than MSSPEC_TREE_LINK_RMAX (Angstrom) are not logged
      RMAXL=4.D0
      TREE_RMAX_ENV=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_LINK_RMAX',
     1     TREE_RMAX_ENV,STATUS=TREE_RMAX_STAT)
      IF(TREE_RMAX_STAT.EQ.0) READ(TREE_RMAX_ENV,*) RMAXL
      IF(TREE_LINK_LOG.EQ.1) THEN
        CALL MS_TREE_LINK_SETUP(JE,NA,RMAXL,NLINK,LKI,LKJ,LKD,LKB)
      ENDIF
      DO ITER=1,MAXIT
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) THEN
            RHO(IRHS)=SUM(CONJG(RHAT(1:N,IRHS))*R(1:N,IRHS))
            IF(ABS(RHO(IRHS)).LE.SMALL.OR.
     1           ABS(OMEGA(IRHS)).LE.SMALL) THEN
              INFO=-70-IRHS
              GOTO 990
            ELSE
              BETA=(RHO(IRHS)/RHOOLD(IRHS))*
     1             (ALPHA(IRHS)/OMEGA(IRHS))
              P(1:N,IRHS)=R(1:N,IRHS)+BETA*
     1             (P(1:N,IRHS)-OMEGA(IRHS)*V(1:N,IRHS))
            ENDIF
          ELSE
            P(1:N,IRHS)=DCMPLX(0.D0,0.D0)
            S(1:N,IRHS)=DCMPLX(0.D0,0.D0)
          ENDIF
        ENDDO
        NACTIVE=0
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) THEN
            NACTIVE=NACTIVE+1
            ACTIVE_INDEX(NACTIVE)=IRHS
            PACK(1:N,NACTIVE)=P(1:N,IRHS)
          ENDIF
        ENDDO
        IF(NACTIVE.EQ.0) EXIT
        CALL MS_MATRIX_ACTION_BLOCK(JE,N,NACTIVE,PACK,WORK)
        IF(TREE_LINK_LOG.EQ.1) THEN
C         pass 1 sends z = p through the links (page: v = A p)
          DO J=1,NACTIVE
            CALL MS_TREE_LINK_LOG(NA,ITER,1,ACTIVE_INDEX(J),PACK(1,J),
     1           Q,START,PARENT,NLINK,LKI,LKJ,LKD,LKB)
          ENDDO
        ENDIF
        CALL MS_TREE_SOLVE(NA,NACTIVE,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,WORK,INFO2)
        IF(INFO2.NE.0) THEN
          INFO=INFO2
          GOTO 990
        ENDIF
        V=DCMPLX(0.D0,0.D0)
        DO J=1,NACTIVE
          IRHS=ACTIVE_INDEX(J)
          V(1:N,IRHS)=WORK(1:N,J)
        ENDDO
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) THEN
            BETA=SUM(CONJG(RHAT(1:N,IRHS))*V(1:N,IRHS))
            IF(ABS(BETA).LE.SMALL) THEN
              INFO=-80-IRHS
              GOTO 990
            ELSE
              ALPHA(IRHS)=RHO(IRHS)/BETA
              S(1:N,IRHS)=R(1:N,IRHS)-
     1             ALPHA(IRHS)*V(1:N,IRHS)
              SNORM=DSQRT(SUM(ABS(S(1:N,IRHS))**2))
              IF(SNORM.LE.TOL*BNORMS(IRHS).AND.TREE_NOSTOP.EQ.0) THEN
                X(1:N,IRHS)=X(1:N,IRHS)+
     1               ALPHA(IRHS)*P(1:N,IRHS)
                R(1:N,IRHS)=S(1:N,IRHS)
                ACTIVE(IRHS)=0
                ITER_RHS(IRHS)=ITER
              ENDIF
            ENDIF
          ELSE
            S(1:N,IRHS)=DCMPLX(0.D0,0.D0)
          ENDIF
        ENDDO
        NACTIVE=0
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) THEN
            NACTIVE=NACTIVE+1
            ACTIVE_INDEX(NACTIVE)=IRHS
            PACK(1:N,NACTIVE)=S(1:N,IRHS)
          ENDIF
        ENDDO
        IF(NACTIVE.EQ.0) EXIT
        CALL MS_MATRIX_ACTION_BLOCK(JE,N,NACTIVE,PACK,WORK)
        IF(TREE_LINK_LOG.EQ.1) THEN
C         pass 2 sends z = s through the links (page: t = A s)
          DO J=1,NACTIVE
            CALL MS_TREE_LINK_LOG(NA,ITER,2,ACTIVE_INDEX(J),PACK(1,J),
     1           Q,START,PARENT,NLINK,LKI,LKJ,LKD,LKB)
          ENDDO
        ENDIF
        CALL MS_TREE_SOLVE(NA,NACTIVE,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,WORK,INFO2)
        IF(INFO2.NE.0) THEN
          INFO=INFO2
          GOTO 990
        ENDIF
        T=DCMPLX(0.D0,0.D0)
        DO J=1,NACTIVE
          IRHS=ACTIVE_INDEX(J)
          T(1:N,IRHS)=WORK(1:N,J)
        ENDDO
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) THEN
            BETA=SUM(CONJG(T(1:N,IRHS))*T(1:N,IRHS))
            IF(ABS(BETA).LE.SMALL) THEN
              INFO=-90-IRHS
              GOTO 990
            ELSE
              OMEGA(IRHS)=SUM(CONJG(T(1:N,IRHS))*S(1:N,IRHS))/BETA
              X(1:N,IRHS)=X(1:N,IRHS)+
     1             ALPHA(IRHS)*P(1:N,IRHS)+
     2             OMEGA(IRHS)*S(1:N,IRHS)
              R(1:N,IRHS)=S(1:N,IRHS)-
     1             OMEGA(IRHS)*T(1:N,IRHS)
              RNORM=DSQRT(SUM(ABS(R(1:N,IRHS))**2))
              IF(RNORM.LE.TOL*BNORMS(IRHS).AND.TREE_NOSTOP.EQ.0) THEN
                ACTIVE(IRHS)=0
                ITER_RHS(IRHS)=ITER
              ELSE
                RHOOLD(IRHS)=RHO(IRHS)
              ENDIF
            ENDIF
          ENDIF
        ENDDO
        IF(TREE_ITER_LOG.EQ.1) THEN
C         Residual and solution size per atom after this iteration
          DO IRHS=1,NRHS
            RNORM=DSQRT(SUM(ABS(R(1:N,IRHS))**2))
            WRITE(6,*) 'TREE_ITER rhs,iter,res=',IRHS,ITER,
     1           RNORM/MAX(BNORMS(IRHS),SMALL)
            DO IA=1,NA
              IS=START(IA)
              IE=START(IA)+Q(IA)-1
              WRITE(6,*) 'TREE_ATOM rhs,iter,atom,rnorm,xnorm=',
     1           IRHS,ITER,IA,
     2           DSQRT(SUM(ABS(R(IS:IE,IRHS))**2)),
     3           DSQRT(SUM(ABS(X(IS:IE,IRHS))**2))
            ENDDO
          ENDDO
        ENDIF
      ENDDO
      DO IRHS=1,NRHS
        IF(ACTIVE(IRHS).EQ.1) THEN
          ITER_RHS(IRHS)=MAXIT
          RNORM=DSQRT(SUM(ABS(R(1:N,IRHS))**2))
          WRITE(6,*) 'TREE_BICGSTAB_MAXIT rhs,res,tol=',IRHS,
     1         RNORM/MAX(BNORMS(IRHS),SMALL),TOL
          IF(ALLOW_INEXACT.EQ.0) THEN
            INFO=-100-IRHS
          ELSE
            WRITE(6,*) 'TREE_BICGSTAB_ALLOW_INEXACT rhs,iter,res=',
     1           IRHS,ITER_RHS(IRHS),RNORM/MAX(BNORMS(IRHS),SMALL)
          ENDIF
        ENDIF
        RNORM=DSQRT(SUM(ABS(R(1:N,IRHS))**2))
        WRITE(6,*) 'TREE_BICGSTAB iterations,residual,rhs=',
     1       ITER_RHS(IRHS),RNORM/MAX(BNORMS(IRHS),SMALL),IRHS
      ENDDO
      IF(TRUE_RESID_DIAG.EQ.1) THEN
C       Diagnostic only: apply the original operator once more and report
C       ||b-Ax||/||b||, distinct from the left-preconditioned recurrence.
        CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,WORK)
        DO IRHS=1,NRHS
          RNORM=DSQRT(SUM(ABS(RHS(1:N,IRHS)-
     1                         WORK(1:N,IRHS))**2))
          WRITE(6,*) 'TREE_BICGSTAB_UNPRECONDITIONED_RESID rhs,res=',
     1         IRHS,RNORM/MAX(DSQRT(SUM(ABS(RHS(1:N,IRHS))**2)),SMALL)
        ENDDO
      ENDIF
      IF(RECYCLE_ENERGY.EQ.1.AND.INFO.EQ.0) THEN
        IF(.NOT.ALLOCATED(XPREV)) THEN
          ALLOCATE(XPREV(N,NRHS))
          WRITE(6,*) 'TREE_BICGSTAB warm-start storage MiB=',
     1         16.D0*DBLE(N)*DBLE(NRHS)/1048576.D0
        ENDIF
        XPREV(1:N,1:NRHS)=X(1:N,1:NRHS)
        PREV_N=N
        PREV_NRHS=NRHS
        PREV_JE=JE
      ELSEIF(RECYCLE_ENERGY.EQ.1) THEN
        PREV_JE=JE
      ENDIF
  990 CONTINUE
      IF(ALLOCATED(LKB)) DEALLOCATE(LKI,LKJ,LKD,LKB)
      DEALLOCATE(R,RHAT,P,V,S,T,WORK,BPRE,RHO,RHOOLD,
     1           PACK,ALPHA,OMEGA,ACTIVE,ITER_RHS,ACTIVE_INDEX,
     2           BNORMS)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_TREE_LINK_SETUP(JE,NA,RMAXL,NLINK,LKI,LKJ,LKD,
     1           LKB)
C
C   Diagnostic only. Builds once per solve the off-diagonal blocks A_ij
C   of (I-GoT) for every directed link with distance <= RMAXL. The
C   blocks do not depend on the iterate, so every iteration reuses them
C   and needs only small matrix-vector products.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      INTEGER JE,NA,NLINK
      REAL*8 RMAXL
      INTEGER, ALLOCATABLE :: LKI(:),LKJ(:)
      REAL*8, ALLOCATABLE :: LKD(:)
      COMPLEX*16, ALLOCATABLE :: LKB(:,:,:)
      REAL*8 DIST
      INTEGER I,J,K,SITE,JTYP,JNUM
      INTEGER, ALLOCATABLE :: STYPE(:),SNUM(:)
C
      ALLOCATE(STYPE(NA),SNUM(NA))
      SITE=0
      DO JTYP=1,N_PROT
        DO JNUM=1,NATYP(JTYP)
          SITE=SITE+1
          STYPE(SITE)=JTYP
          SNUM(SITE)=JNUM
        ENDDO
      ENDDO
C     First pass: count the links in range
      NLINK=0
      DO I=1,NA
        DO J=1,NA
          IF(J.NE.I) THEN
            CALL MS_LINK_DIST(STYPE(I),SNUM(I),STYPE(J),SNUM(J),DIST)
            IF(DIST.LE.RMAXL) NLINK=NLINK+1
          ENDIF
        ENDDO
      ENDDO
      ALLOCATE(LKI(NLINK),LKJ(NLINK),LKD(NLINK))
      ALLOCATE(LKB(LINMAX,LINMAX,NLINK))
C     Second pass: store the link indices, distances and blocks
      K=0
      DO I=1,NA
        DO J=1,NA
          IF(J.NE.I) THEN
            CALL MS_LINK_DIST(STYPE(I),SNUM(I),STYPE(J),SNUM(J),DIST)
            IF(DIST.LE.RMAXL) THEN
              K=K+1
              LKI(K)=I
              LKJ(K)=J
              LKD(K)=DIST
              CALL MS_TREE_PAIR_BLOCK(JE,STYPE(I),SNUM(I),
     1             STYPE(J),SNUM(J),LKB(1,1,K))
            ENDIF
          ENDIF
        ENDDO
      ENDDO
      DEALLOCATE(STYPE,SNUM)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_LINK_DIST(STYPE1,SNUM1,STYPE2,SNUM2,DIST)
C
C   Diagnostic only. Distance between two atoms given by type and number.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      INTEGER STYPE1,SNUM1,STYPE2,SNUM2
      REAL*8 DIST,DX,DY,DZ
      DX=DBLE(SYM_AT(1,NCORR(SNUM1,STYPE1))-
     1        SYM_AT(1,NCORR(SNUM2,STYPE2)))
      DY=DBLE(SYM_AT(2,NCORR(SNUM1,STYPE1))-
     1        SYM_AT(2,NCORR(SNUM2,STYPE2)))
      DZ=DBLE(SYM_AT(3,NCORR(SNUM1,STYPE1))-
     1        SYM_AT(3,NCORR(SNUM2,STYPE2)))
      DIST=DSQRT(DX*DX+DY*DY+DZ*DZ)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_TREE_LINK_LOG(NA,ITER,PASS,IRHS,Z,Q,START,PARENT,
     1           NLINK,LKI,LKJ,LKD,LKB)
C
C   Diagnostic only, for the link animation. For the vector Z that one
C   bounce pass sends through the links (PASS 1: Z = p, PASS 2: Z = s),
C   writes the bounce flux on every stored directed link atom i <- atom j:
C   flux = ||A_ij Z_j||, where A_ij is the stored block of (I-GoT).
C   The flux of an undirected link is the sum over both directions and
C   both passes of an iteration. tree = 1 if the link is in the spanning tree.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      INTEGER NA,ITER,PASS,IRHS,NLINK
      INTEGER Q(NA),START(NA),PARENT(NA)
      COMPLEX*16 Z(*)
      INTEGER LKI(NLINK),LKJ(NLINK)
      REAL*8 LKD(NLINK)
      COMPLEX*16 LKB(LINMAX,LINMAX,NLINK)
      COMPLEX*16 Y(LINMAX)
      REAL*8 FLUX
      INTEGER I,J,K,KL,M2,ITREE
C
      IF(ITER.EQ.1.AND.PASS.EQ.1.AND.IRHS.EQ.1) THEN
        DO I=1,NA
          WRITE(6,*) 'TREE_PARENT atom,parent=',I,PARENT(I)
        ENDDO
      ENDIF
      DO KL=1,NLINK
        I=LKI(KL)
        J=LKJ(KL)
        FLUX=0.D0
        DO K=1,Q(I)
          Y(K)=DCMPLX(0.D0,0.D0)
          DO M2=1,Q(J)
            Y(K)=Y(K)+LKB(K,M2,KL)*Z(START(J)+M2-1)
          ENDDO
          FLUX=FLUX+ABS(Y(K))**2
        ENDDO
        FLUX=DSQRT(FLUX)
        ITREE=0
        IF(PARENT(I).EQ.J.OR.PARENT(J).EQ.I) ITREE=1
        WRITE(6,*) 'TREE_LINK rhs,iter,pass,atom,from,tree,dist,flux=',
     1     IRHS,ITER,PASS,I,J,ITREE,LKD(KL),FLUX
      ENDDO
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_TREE_GMRES(JE,N,NA,NRHS,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,RHS,XOUT,MAXIT,TOL,RESTART,INFO)
C
C   Restarted GMRES on the left-preconditioned system M**(-1) A x =
C   M**(-1) b, where M is the existing exact block-tree factorization.
C   A is applied by the production streamed block action.
C
      USE DIM_MOD
      USE, INTRINSIC :: IEEE_ARITHMETIC
      INTEGER JE,N,NA,NRHS,Q(NA),START(NA),PARENT(NA),VISIT(NA)
      INTEGER MAXIT,RESTART,INFO,IPIV(LINMAX,NA)
      INTEGER NMAX,MMAX,I,J,IRHS,NACT,IDX,INFO2,LWORK
      INTEGER, ALLOCATABLE :: ACTIVE(:),K(:),ITERS(:),AIDX(:)
      INTEGER, ALLOCATABLE :: BROKE(:)
      COMPLEX*16 LU(LINMAX,LINMAX,NA),EP(LINMAX,LINMAX,NA)
      COMPLEX*16 EC(LINMAX,LINMAX,NA)
      COMPLEX*16 RHS(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16 XOUT(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16, ALLOCATABLE :: V(:,:,:),H(:,:,:),G(:,:)
      COMPLEX*16, ALLOCATABLE :: BPRE(:,:),R(:,:),PACK(:,:)
      COMPLEX*16, ALLOCATABLE :: W(:,:),AX(:,:)
      COMPLEX*16 LSWORK(8192),ZDOTC
      REAL*8 TOL,BETA,WNORM
      REAL*8, ALLOCATABLE :: BNORMS(:),RNORMS(:)
      EXTERNAL ZDOTC
      INFO=0
      NMAX=LINMAX*NATCLU_M
      MMAX=MAX(2,MIN(12,RESTART))
      LWORK=8192
      ALLOCATE(V(NMAX,MMAX+1,NRHS),H(MMAX+1,MMAX,NRHS))
      ALLOCATE(G(MMAX+1,NRHS),BPRE(NMAX,NRHS),R(NMAX,NRHS))
      ALLOCATE(PACK(NMAX,NRHS),W(NMAX,NRHS),AX(NMAX,NRHS))
      ALLOCATE(ACTIVE(NRHS),K(NRHS),ITERS(NRHS),AIDX(NRHS))
      ALLOCATE(BROKE(NRHS),BNORMS(NRHS),RNORMS(NRHS))
      BPRE=RHS
      CALL MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1     LU,IPIV,EP,EC,BPRE,INFO2)
      IF(INFO2.NE.0) THEN
        INFO=INFO2
        GOTO 990
      ENDIF
      XOUT=DCMPLX(0.D0,0.D0)
      R=BPRE
      DO IRHS=1,NRHS
        BNORMS(IRHS)=DSQRT(SUM(ABS(BPRE(1:N,IRHS))**2))
        ITERS(IRHS)=0
        ACTIVE(IRHS)=1
        BROKE(IRHS)=0
        IF(.NOT.IEEE_IS_FINITE(BNORMS(IRHS)) ) THEN
          INFO=-150-IRHS
          GOTO 990
        ELSEIF(BNORMS(IRHS).LE.1.D-280) THEN
          ACTIVE(IRHS)=0
        ENDIF
      ENDDO
      DO WHILE(ANY(ACTIVE.EQ.1))
        H=DCMPLX(0.D0,0.D0)
        G=DCMPLX(0.D0,0.D0)
        V=DCMPLX(0.D0,0.D0)
        K=0
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1) THEN
            BETA=DSQRT(SUM(ABS(R(1:N,IRHS))**2))
            IF(.NOT.IEEE_IS_FINITE(BETA)) THEN
              INFO=-160-IRHS
              GOTO 990
            ELSEIF(BETA.LE.TOL*MAX(BNORMS(IRHS),1.D-280)) THEN
              ACTIVE(IRHS)=0
            ELSE
              V(1:N,1,IRHS)=R(1:N,IRHS)/BETA
              G(1,IRHS)=DCMPLX(BETA,0.D0)
            ENDIF
          ENDIF
        ENDDO
        IF(ALL(ACTIVE.EQ.0)) EXIT
        DO J=1,MMAX
          NACT=0
          DO IRHS=1,NRHS
            IF(ACTIVE(IRHS).EQ.1.AND.ITERS(IRHS).LT.MAXIT) THEN
              NACT=NACT+1
              AIDX(NACT)=IRHS
              PACK(1:N,NACT)=V(1:N,J,IRHS)
            ENDIF
          ENDDO
          IF(NACT.EQ.0) EXIT
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NACT,PACK,W)
          CALL MS_TREE_SOLVE(NA,NACT,Q,START,PARENT,VISIT,
     1         LU,IPIV,EP,EC,W,INFO2)
          IF(INFO2.NE.0) THEN
            INFO=INFO2
            GOTO 990
          ENDIF
          DO IDX=1,NACT
            IRHS=AIDX(IDX)
            DO I=1,J
              H(I,J,IRHS)=ZDOTC(N,V(1,I,IRHS),1,W(1,IDX),1)
              W(1:N,IDX)=W(1:N,IDX)-H(I,J,IRHS)*
     1                             V(1:N,I,IRHS)
            ENDDO
            WNORM=DSQRT(SUM(ABS(W(1:N,IDX))**2))
            IF(.NOT.IEEE_IS_FINITE(WNORM)) THEN
              INFO=-170-IRHS
              GOTO 990
            ENDIF
            H(J+1,J,IRHS)=DCMPLX(WNORM,0.D0)
            K(IRHS)=J
            ITERS(IRHS)=ITERS(IRHS)+1
            IF(WNORM.GT.1.D-14) THEN
              V(1:N,J+1,IRHS)=W(1:N,IDX)/WNORM
            ELSE
              ACTIVE(IRHS)=0
              BROKE(IRHS)=1
            ENDIF
          ENDDO
        ENDDO
        DO IRHS=1,NRHS
          IF(K(IRHS).GT.0) THEN
            CALL ZGELS('N',K(IRHS)+1,K(IRHS),1,H(1,1,IRHS),
     1           MMAX+1,G(1,IRHS),MMAX+1,LSWORK,LWORK,INFO2)
            IF(INFO2.NE.0) THEN
              INFO=-180-INFO2
              GOTO 990
            ENDIF
            DO J=1,K(IRHS)
              XOUT(1:N,IRHS)=XOUT(1:N,IRHS)+
     1             V(1:N,J,IRHS)*G(J,IRHS)
            ENDDO
          ENDIF
        ENDDO
        CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,XOUT,AX)
        CALL MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,AX,INFO2)
        IF(INFO2.NE.0) THEN
          INFO=INFO2
          GOTO 990
        ENDIF
        R=BPRE-AX
        DO IRHS=1,NRHS
          IF(ACTIVE(IRHS).EQ.1.OR.BROKE(IRHS).EQ.1) THEN
            RNORMS(IRHS)=DSQRT(SUM(ABS(R(1:N,IRHS))**2))
            IF(.NOT.IEEE_IS_FINITE(RNORMS(IRHS))) THEN
              INFO=-190-IRHS
              GOTO 990
            ELSEIF(RNORMS(IRHS).LE.
     1             TOL*MAX(BNORMS(IRHS),1.D-280)) THEN
              ACTIVE(IRHS)=0
              BROKE(IRHS)=0
            ELSEIF(BROKE(IRHS).EQ.1.OR.ITERS(IRHS).GE.MAXIT) THEN
              INFO=-200-IRHS
              GOTO 990
            ENDIF
          ENDIF
        ENDDO
      ENDDO
      DO IRHS=1,NRHS
        WRITE(6,*) 'TREE_GMRES iterations,rhs=',ITERS(IRHS),IRHS
      ENDDO
  990 CONTINUE
      DEALLOCATE(V,H,G,BPRE,R,PACK,W,AX,ACTIVE,K,ITERS,AIDX,
     1           BROKE,BNORMS,RNORMS)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_TREE_PROBE_ACTION(JE,N,NA,Q,START,PARENT,VISIT,
     1          LU,IPIV,EP,EC,NPROBE)
      USE DIM_MOD
      INTEGER JE,N,NA,NPROBE,Q(NA),START(NA),PARENT(NA),VISIT(NA)
      INTEGER IPIV(LINMAX,NA),INFO,P,I,J,K,QP,QC
      INTEGER CLOCK0,CLOCK1,CLOCK_RATE,CLOCK_MAX
      COMPLEX*16 LU(LINMAX,LINMAX,NA),EP(LINMAX,LINMAX,NA)
      COMPLEX*16 EC(LINMAX,LINMAX,NA)
      COMPLEX*16, ALLOCATABLE :: V(:,:),FULL(:,:),TREE(:,:),R(:,:)
      REAL*8 VNORM,ZNORM,RATIO,RATIO_SUM,RATIO_MAX,ELAPSED
      ALLOCATE(V(LINMAX*NATCLU_M,1),FULL(LINMAX*NATCLU_M,1))
      ALLOCATE(TREE(LINMAX*NATCLU_M,1),R(LINMAX*NATCLU_M,1))
      RATIO_SUM=0.D0
      RATIO_MAX=0.D0
      CALL SYSTEM_CLOCK(CLOCK0,CLOCK_RATE,CLOCK_MAX)
      DO P=1,NPROBE
        V=DCMPLX(0.D0,0.D0)
        DO I=1,N
          IF(DSIN(DBLE(I)*12.9898D0+DBLE(P)*78.233D0)
     1       .GE.0.D0) THEN
            V(I,1)=DCMPLX(1.D0,0.D0)
          ELSE
            V(I,1)=DCMPLX(-1.D0,0.D0)
          ENDIF
        ENDDO
        VNORM=DSQRT(SUM(ABS(V(1:N,1))**2))
        CALL MS_MATRIX_ACTION_BLOCK(JE,N,1,V,FULL)
        TREE=V
        DO I=2,NA
          QP=Q(PARENT(I))
          QC=Q(I)
          DO J=1,QP
            DO K=1,QC
              TREE(START(PARENT(I))+J-1,1)=
     1          TREE(START(PARENT(I))+J-1,1)+
     2          EP(J,K,I)*V(START(I)+K-1,1)
            ENDDO
          ENDDO
          DO J=1,QC
            DO K=1,QP
              TREE(START(I)+J-1,1)=TREE(START(I)+J-1,1)+
     1          EC(J,K,I)*V(START(PARENT(I))+K-1,1)
            ENDDO
          ENDDO
        ENDDO
        R=DCMPLX(0.D0,0.D0)
        R(1:N,1)=FULL(1:N,1)-TREE(1:N,1)
        CALL MS_TREE_SOLVE(NA,1,Q,START,PARENT,VISIT,
     1       LU,IPIV,EP,EC,R,INFO)
        IF(INFO.NE.0) THEN
          WRITE(6,*) 'TREE_PRECOND_PROBE_FAILED',INFO
          DEALLOCATE(V,FULL,TREE,R)
          RETURN
        ENDIF
        ZNORM=DSQRT(SUM(ABS(R(1:N,1))**2))
        RATIO=ZNORM/MAX(VNORM,1.D-300)
        RATIO_SUM=RATIO_SUM+RATIO
        RATIO_MAX=MAX(RATIO_MAX,RATIO)
        WRITE(6,*) 'TREE_PRECOND_PROBE',P,RATIO
      ENDDO
      CALL SYSTEM_CLOCK(CLOCK1,CLOCK_RATE,CLOCK_MAX)
      ELAPSED=DBLE(CLOCK1-CLOCK0)/MAX(DBLE(CLOCK_RATE),1.D0)
      WRITE(6,*) 'TREE_PRECOND_PROBE_SUMMARY',NPROBE,
     1     RATIO_SUM/DBLE(NPROBE),RATIO_MAX,ELAPSED
      DEALLOCATE(V,FULL,TREE,R)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_TREE_SOLVE(NA,NRHS,Q,START,PARENT,VISIT,
     1          LU,IPIV,EP,EC,B,INFO)
      USE DIM_MOD
      INTEGER NA,NRHS,Q(NA),START(NA),PARENT(NA),VISIT(NA)
      INTEGER IPIV(LINMAX,NA),INFO,I,J,K,L,T,QP,QC,INFO2
      COMPLEX*16 LU(LINMAX,LINMAX,NA),EP(LINMAX,LINMAX,NA)
      COMPLEX*16 EC(LINMAX,LINMAX,NA)
      COMPLEX*16 B(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16, ALLOCATABLE :: TMP(:,:)
      ALLOCATE(TMP(LINMAX,NRHS))
      INFO=0
C     Child elimination: update parent RHS after solving child block.
      DO K=NA,2,-1
        I=VISIT(K)
        QP=Q(PARENT(I))
        QC=Q(I)
        TMP=DCMPLX(0.D0,0.D0)
        TMP(1:QC,1:NRHS)=B(START(I):START(I)+QC-1,1:NRHS)
        CALL ZGETRS('N',QC,NRHS,LU(1,1,I),LINMAX,
     1              IPIV(1,I),TMP,LINMAX,INFO2)
        IF(INFO2.NE.0) THEN
          INFO=-40-INFO2
          DEALLOCATE(TMP)
          RETURN
        ENDIF
        DO T=1,NRHS
          DO J=1,QP
            DO L=1,QC
              B(START(PARENT(I))+J-1,T)=
     1          B(START(PARENT(I))+J-1,T)-EP(J,L,I)*TMP(L,T)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C     Root solve followed by forward substitution through the tree.
      TMP=DCMPLX(0.D0,0.D0)
      TMP(1:Q(1),1:NRHS)=B(START(1):START(1)+Q(1)-1,1:NRHS)
      CALL ZGETRS('N',Q(1),NRHS,LU(1,1,1),LINMAX,
     1            IPIV(1,1),TMP,LINMAX,INFO2)
      IF(INFO2.NE.0) INFO=-50-INFO2
      B(START(1):START(1)+Q(1)-1,1:NRHS)=TMP(1:Q(1),1:NRHS)
      DO K=2,NA
        I=VISIT(K)
        QP=Q(PARENT(I))
        QC=Q(I)
        DO T=1,NRHS
          DO J=1,QC
            DO L=1,QP
              B(START(I)+J-1,T)=B(START(I)+J-1,T)-
     1          EC(J,L,I)*B(START(PARENT(I))+L-1,T)
            ENDDO
          ENDDO
        ENDDO
        TMP=DCMPLX(0.D0,0.D0)
        TMP(1:QC,1:NRHS)=B(START(I):START(I)+QC-1,1:NRHS)
        CALL ZGETRS('N',QC,NRHS,LU(1,1,I),LINMAX,
     1              IPIV(1,I),TMP,LINMAX,INFO2)
        IF(INFO2.NE.0) INFO=-60-INFO2
        B(START(I):START(I)+QC-1,1:NRHS)=TMP(1:QC,1:NRHS)
      ENDDO
      DEALLOCATE(TMP)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_TREE_PAIR_BLOCK(JE,DTYPE,DNUM,STYPE,SNUM,B)
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      INTEGER JE,DTYPE,DNUM,STYPE,SNUM,LJ,LK,MJ,MK,LD,LS
      INTEGER LMIN,LMAXV,L,M,IBESS,ID,IS
      COMPLEX*16 B(LINMAX,LINMAX),HL1(0:2*NL_M)
      COMPLEX*16 SUM_L,IC,EXPKJ,TLK,YLM(0:2*NL_M,-2*NL_M:2*NL_M)
      REAL*8 PI,ATTKJ,XKJ,YKJ,ZKJ,RKJ,ZDKJ,KRKJ,GNT(0:N_GAUNT)
      DATA PI /3.1415926535898D0/
      IC=DCMPLX(0.D0,1.D0)
      B=DCMPLX(0.D0,0.D0)
      XKJ=DBLE(SYM_AT(1,NCORR(DNUM,DTYPE))-
     1         SYM_AT(1,NCORR(SNUM,STYPE)))
      YKJ=DBLE(SYM_AT(2,NCORR(DNUM,DTYPE))-
     1         SYM_AT(2,NCORR(SNUM,STYPE)))
      ZKJ=DBLE(SYM_AT(3,NCORR(DNUM,DTYPE))-
     1         SYM_AT(3,NCORR(SNUM,STYPE)))
      RKJ=DSQRT(XKJ*XKJ+YKJ*YKJ+ZKJ*ZKJ)
      KRKJ=DBLE(VK(JE))*RKJ
      ATTKJ=DEXP(-DIMAG(DCMPLX(VK(JE)))*RKJ)
      EXPKJ=(XKJ+IC*YKJ)/RKJ
      ZDKJ=ZKJ/RKJ
      LD=LMAX(DTYPE,JE)
      LS=LMAX(STYPE,JE)
      CALL SPH_HAR2(2*NL_M,ZDKJ,EXPKJ,YLM,LD+LS)
      CALL BESPHE2(LD+LS+1,3,KRKJ,HL1)
      IS=0
      DO LJ=0,LS
        DO MJ=-LJ,LJ
          IS=IS+1
          ID=0
          DO LK=0,LD
            LMIN=ABS(LK-LJ)
            LMAXV=LK+LJ
            TLK=DCMPLX(TL(LK,1,DTYPE,JE))
            DO MK=-LK,LK
              ID=ID+1
              CALL GAUNT2(LK,MK,LJ,MJ,GNT)
              SUM_L=DCMPLX(0.D0,0.D0)
              DO L=LMIN,LMAXV,2
                M=MJ-MK
                IF(ABS(M).LE.L) SUM_L=SUM_L+(IC**L)*HL1(L)*
     1                                      YLM(L,M)*GNT(L)
              ENDDO
              SUM_L=SUM_L*ATTKJ*4.D0*PI*IC
              B(ID,IS)=-TLK*SUM_L
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_DENSE_ASSEMBLE(JE,N,SM,LDSM,INFO)
C
C   Assemble the dense multiple-scattering matrix A=I-GoT from the exact
C   pair blocks. Used only by the dense-LU fallback of INV_MAT_MS.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      INTEGER JE,N,LDSM,INFO,JTYP,JNUM,KTYP,KNUM,JOFF,KOFF
      INTEGER NJ,NK,I,K
      COMPLEX*16 SM(LDSM,LDSM)
      COMPLEX*16, ALLOCATABLE :: BLK(:,:)
      INFO=0
      ALLOCATE(BLK(LINMAX,LINMAX))
      SM(1:N,1:N)=DCMPLX(0.D0,0.D0)
      JOFF=0
      DO JTYP=1,N_PROT
        NJ=(LMAX(JTYP,JE)+1)**2
        DO JNUM=1,NATYP(JTYP)
          KOFF=0
          DO KTYP=1,N_PROT
            NK=(LMAX(KTYP,JE)+1)**2
            DO KNUM=1,NATYP(KTYP)
              IF(KTYP.EQ.JTYP.AND.KNUM.EQ.JNUM) THEN
                DO I=1,NJ
                  SM(JOFF+I,JOFF+I)=DCMPLX(1.D0,0.D0)
                ENDDO
              ELSE
C               destination (K) row block, source (J) column block
                CALL MS_TREE_PAIR_BLOCK(JE,KTYP,KNUM,JTYP,JNUM,BLK)
                DO I=1,NJ
                  DO K=1,NK
                    SM(KOFF+K,JOFF+I)=BLK(K,I)
                  ENDDO
                ENDDO
              ENDIF
              KOFF=KOFF+NK
            ENDDO
          ENDDO
          JOFF=JOFF+NJ
        ENDDO
      ENDDO
      IF(JOFF.NE.N) INFO=-1
      DEALLOCATE(BLK)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_MATRIX_ACTION(JE,N,X,Y)
C
C   Stream the production multiple-scattering matrix action Y=(I-GoT)X.
C   The element expression matches INV_MAT_MS. No dense matrix is stored.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
C
      COMPLEX*16 X(LINMAX*NATCLU_M),Y(LINMAX*NATCLU_M)
      COMPLEX*16 HL1(0:2*NL_M),SUM_L,IC,EXPKJ,TLK
      COMPLEX*16 YLM(0:2*NL_M,-2*NL_M:2*NL_M)
      REAL*8 PI,ATTKJ,XKJ,YKJ,ZKJ,RKJ,ZDKJ,KRKJ,GNT(0:N_GAUNT)
      INTEGER JE,N,JTYP,JNUM,JATL,KTYP,KNUM,KATL,LMJ,LMK
      INTEGER LJ,LK,MJ,MK,L_MIN,L_MAX,L,JLIN,KLIN
      INTEGER IBESS,M
      DATA PI /3.1415926535898D0/
C
      IC=DCMPLX(0.D0,1.D0)
      DO KLIN=1,N
        Y(KLIN)=DCMPLX(0.D0,0.D0)
      ENDDO
      IBESS=3
      JLIN=0
      DO JTYP=1,N_PROT
        LMJ=LMAX(JTYP,JE)
        DO JNUM=1,NATYP(JTYP)
          JATL=NCORR(JNUM,JTYP)
          XJ=SYM_AT(1,JATL)
          YJ=SYM_AT(2,JATL)
          ZJ=SYM_AT(3,JATL)
          DO LJ=0,LMJ
            DO MJ=-LJ,LJ
              JLIN=JLIN+1
              KLIN=0
              DO KTYP=1,N_PROT
                LMK=LMAX(KTYP,JE)
                DO KNUM=1,NATYP(KTYP)
                  KATL=NCORR(KNUM,KTYP)
                  IF(KATL.NE.JATL) THEN
                    XKJ=DBLE(SYM_AT(1,KATL)-XJ)
                    YKJ=DBLE(SYM_AT(2,KATL)-YJ)
                    ZKJ=DBLE(SYM_AT(3,KATL)-ZJ)
                    RKJ=DSQRT(XKJ*XKJ+YKJ*YKJ+ZKJ*ZKJ)
                    KRKJ=DBLE(VK(JE))*RKJ
                    ATTKJ=DEXP(-DIMAG(DCMPLX(VK(JE)))*RKJ)
                    EXPKJ=(XKJ+IC*YKJ)/RKJ
                    ZDKJ=ZKJ/RKJ
                    CALL SPH_HAR2(2*NL_M,ZDKJ,EXPKJ,YLM,LMJ+LMK)
                    CALL BESPHE2(LMJ+LMK+1,IBESS,KRKJ,HL1)
                  ENDIF
                  DO LK=0,LMK
                    L_MIN=ABS(LK-LJ)
                    L_MAX=LK+LJ
                    TLK=DCMPLX(TL(LK,1,KTYP,JE))
                    DO MK=-LK,LK
                      KLIN=KLIN+1
                      IF(KLIN.EQ.JLIN) Y(KLIN)=Y(KLIN)+X(JLIN)
                      IF(KATL.NE.JATL) THEN
                        CALL GAUNT2(LK,MK,LJ,MJ,GNT)
                        SUM_L=DCMPLX(0.D0,0.D0)
                        DO L=L_MIN,L_MAX,2
                          M=MJ-MK
                          IF(ABS(M).LE.L) THEN
                            SUM_L=SUM_L+(IC**L)*HL1(L)*
     1                             YLM(L,M)*GNT(L)
                          ENDIF
                        ENDDO
                        SUM_L=SUM_L*ATTKJ*4.D0*PI*IC
                        Y(KLIN)=Y(KLIN)-TLK*SUM_L*X(JLIN)
                      ENDIF
                    ENDDO
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      IF(JLIN.NE.N) THEN
        WRITE(6,*) 'MS_MATRIX_ACTION dimension mismatch:',JLIN,N
      ENDIF
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,Y)
C
C   Apply one streamed interaction assembly to several source vectors.
C   Geometry is evaluated once per ordered atom pair. The real Gaunt table
C   is reused while the maximum angular momentum remains unchanged.
C
      USE DIM_MOD
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      USE MS_SWEEP_MOD
      INTEGER JE,N,NRHS,JTYP,JNUM,JATL,KTYP,KNUM,KATL,LMJ,LMK
      INTEGER LJ,LK,MJ,MK,L_MIN,L_MAX,L,JLIN,KLIN,IBESS,M,IRHS
      INTEGER PROFILE,CLOCK0,CLOCK1,CLOCK_RATE,IPROFLEN,IPROFSTAT
      INTEGER NATOMS,QJ,QK,QSUM,QSELF,NGEOM,NGAUNTCALL
      INTEGER LMAXMAX,QMAX,NGCACHE,JLOC,KLOC,JBASE,KBASE
      INTEGER NGEOMNEW,NGAUNTNEW,ICH
      INTEGER SHELL_OPT,SHELLOPT_STATUS,SHELLOPT_LEN
      INTEGER NTHREAD,THREADREQ,THREADLEN,THREADSTAT,IOS
      INTEGER JATOM,KATOM
      INTEGER ILO,IHI,IROW0,IROW1
      LOGICAL USEMASK
      INTEGER OMP_GET_MAX_THREADS
      INTEGER PAIRQ,PAIRL,PAIRLM,PAIRLOC
      INTEGER*8 CACHEBYTES,CACHELIMIT
      COMPLEX*16 X(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16 Y(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16 HL1(0:2*NL_M),SUM_L,IC,EXPKJ,TLK
      COMPLEX*16 YLM(0:2*NL_M,-2*NL_M:2*NL_M)
      REAL*8 PI,ATTKJ,XJ,YJ,ZJ,XKJ,YKJ,ZKJ,RKJ,ZDKJ,KRKJ
      REAL*8 ACTION_SEC
      LOGICAL CACHE_OK
      LOGICAL CACHE_ENABLED
      LOGICAL CACHE_SINGLE
      CHARACTER*1 CACHEVAL
      CHARACTER*1 CACHEPRECVAL
      CHARACTER*1 SHELLOPT_ENV
      INTEGER CACHELEN,CACHESTAT
      LOGICAL AXIAL_ENABLED
      INTEGER AXCHECK,AXVARC,CHKLEN0,CHKSTAT0,AXVLEN0,AXVSTAT0
      CHARACTER*1 CHKVAL0
      CHARACTER*8 AXVSTR0
      COMMON /MSAXENV/ AXCHECK,AXVARC
      CHARACTER*1 AXIALVAL
      INTEGER AXIALLEN,AXIALSTAT
      INTEGER CACHEPRECLEN,CACHEPRECSTAT
      INTEGER, SAVE :: OLDJE=-1,OLDNATOMS=-1,OLDLMAX=-1
      INTEGER, ALLOCATABLE, SAVE :: OLDTYPE(:),OLDNUM(:),OLDLM(:)
      REAL*8, ALLOCATABLE, SAVE :: OLDCOORD(:,:)
      COMPLEX*16, SAVE :: OLDVK=DCMPLX(0.D0,0.D0)
      LOGICAL, SAVE :: GEOMVALID=.FALSE.
      COMPLEX*16, ALLOCATABLE, SAVE :: PAIRY(:,:,:),PAIRH(:,:,:)
      COMPLEX, ALLOCATABLE, SAVE :: PAIRY_SP(:,:,:),PAIRH_SP(:,:,:)
      REAL*8, ALLOCATABLE, SAVE :: PAIRA(:,:)
      CHARACTER*1 PROFVAL
      CHARACTER*32 THREADVAL
      INTEGER, ALLOCATABLE :: LCH(:),MCH(:)
      INTEGER, ALLOCATABLE :: ATOM_TYPE(:),ATOM_NUM(:),ATOM_BASE(:)
      INTEGER, ALLOCATABLE :: ATOM_Q(:),ATOM_LMAX(:)
      REAL*8, ALLOCATABLE, SAVE :: GNTAB(:,:,:)
      REAL*8, ALLOCATABLE :: GNTWORK(:)
      EXTERNAL OMP_GET_MAX_THREADS
      INTEGER, SAVE :: GNTAB_LMAX=-1
      DATA PI /3.1415926535898D0/
C
      PROFILE=0
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_ACTION_PROFILE',
     1     PROFVAL,LENGTH=IPROFLEN,STATUS=IPROFSTAT)
      IF(IPROFSTAT.EQ.0.AND.IPROFLEN.GT.0) THEN
        IF(PROFVAL(1:1).EQ.'1') PROFILE=1
      ENDIF
      THREADREQ=1
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_ACTION_THREADS',
     1     THREADVAL,LENGTH=THREADLEN,STATUS=THREADSTAT)
      IF(THREADSTAT.EQ.0.AND.THREADLEN.GT.0) THEN
        READ(THREADVAL,*,IOSTAT=IOS) THREADREQ
        IF(IOS.NE.0) THREADREQ=1
      ENDIF
      THREADREQ=MAX(1,THREADREQ)
      NTHREAD=MIN(THREADREQ,OMP_GET_MAX_THREADS())
      NTHREAD=MAX(1,NTHREAD)
      NATOMS=0
      LMAXMAX=0
      DO JTYP=1,N_PROT
        LMJ=LMAX(JTYP,JE)
        NATOMS=NATOMS+NATYP(JTYP)
        LMAXMAX=MAX(LMAXMAX,LMJ)
      ENDDO
      QMAX=(LMAXMAX+1)*(LMAXMAX+1)
      NGCACHE=2*LMAXMAX
      IF(PROFILE.EQ.1) THEN
        QSUM=0
        QSELF=0
        DO JTYP=1,N_PROT
          LMJ=LMAX(JTYP,JE)
          QJ=(LMJ+1)*(LMJ+1)
          QSUM=QSUM+NATYP(JTYP)*QJ
          QSELF=QSELF+NATYP(JTYP)*QJ*QJ
        ENDDO
        NGEOM=QSUM*(NATOMS-1)
        NGAUNTCALL=QSUM*QSUM-QSELF
        NGEOMNEW=NATOMS*(NATOMS-1)
        NGAUNTNEW=QMAX*QMAX
        WRITE(6,*) 'TREE_ACTION_PROFILE_BASE_CALLS',NGEOM,
     1             NGAUNTCALL
        WRITE(6,*) 'TREE_ACTION_PROFILE_CACHED_CALLS',NGEOMNEW,
     1             NGAUNTNEW
        WRITE(6,*) 'TREE_ACTION_PROFILE_CACHE_BYTES',
     1             8*(NGCACHE+1)*QMAX*QMAX
      ENDIF
      IF(PROFILE.EQ.1) CALL SYSTEM_CLOCK(CLOCK0,CLOCK_RATE)
C
C     Build angle-independent Gaunt coefficients on a cache miss.
C     The maximum required L is LJ+LK, no larger than 2*LMAXMAX.
      IF(.NOT.ALLOCATED(GNTAB).OR.GNTAB_LMAX.NE.LMAXMAX) THEN
        IF(ALLOCATED(GNTAB)) DEALLOCATE(GNTAB)
        ALLOCATE(LCH(QMAX),MCH(QMAX))
        ICH=0
        DO LJ=0,LMAXMAX
          DO MJ=-LJ,LJ
            ICH=ICH+1
            LCH(ICH)=LJ
            MCH(ICH)=MJ
          ENDDO
        ENDDO
        ALLOCATE(GNTAB(0:NGCACHE,QMAX,QMAX))
        ALLOCATE(GNTWORK(0:N_GAUNT))
        DO JLOC=1,QMAX
          DO KLOC=1,QMAX
            GNTWORK=0.D0
            CALL GAUNT2(LCH(KLOC),MCH(KLOC),LCH(JLOC),MCH(JLOC),
     1                  GNTWORK)
            GNTAB(:,JLOC,KLOC)=GNTWORK(0:NGCACHE)
          ENDDO
        ENDDO
        DEALLOCATE(GNTWORK,LCH,MCH)
        GNTAB_LMAX=LMAXMAX
      ENDIF
      IC=DCMPLX(0.D0,1.D0)
      IBESS=3
      JBASE=0
      JATOM=0
      ALLOCATE(ATOM_TYPE(NATOMS),ATOM_NUM(NATOMS),
     1         ATOM_BASE(NATOMS),ATOM_Q(NATOMS),ATOM_LMAX(NATOMS))
      DO JTYP=1,N_PROT
        LMJ=LMAX(JTYP,JE)
        QJ=(LMJ+1)*(LMJ+1)
        DO JNUM=1,NATYP(JTYP)
          JATOM=JATOM+1
          ATOM_TYPE(JATOM)=JTYP
          ATOM_NUM(JATOM)=JNUM
          ATOM_BASE(JATOM)=JBASE
          ATOM_Q(JATOM)=QJ
          ATOM_LMAX(JATOM)=LMJ
          JBASE=JBASE+QJ
        ENDDO
      ENDDO
      IF(JBASE.NE.N) THEN
        WRITE(6,*) 'MS_MATRIX_ACTION_BLOCK dimension mismatch:',
     1             JBASE,N
      ENDIF
C     Optional target-atom range for sweep (row-block) actions.
C     IATLO=0 means all atoms; set by MS_SWEEP_MF only.
      ILO=1
      IHI=NATOMS
      USEMASK=ALLOCATED(SW_MASK)
      IF(USEMASK) THEN
        IF(SIZE(SW_MASK).LT.NATOMS) USEMASK=.FALSE.
      ENDIF
      IF((.NOT.USEMASK).AND.(SW_LO.GE.1).AND.(SW_HI.GE.SW_LO)
     1   .AND.(SW_HI.LE.NATOMS)) THEN
        ILO=SW_LO
        IHI=SW_HI
      ENDIF
C
C     Reuse exact pair geometry across repeated Krylov operator actions.
C     This cache contains spherical harmonics, spherical Bessel factors,
C     and attenuation; energy-dependent T-matrix factors remain live.
      PAIRLM=2*LMAXMAX
      PAIRQ=(PAIRLM+1)*(PAIRLM+1)
      PAIRL=PAIRLM+1
      CACHELIMIT=536870912
      CACHEBYTES=16_8*INT(NATOMS,8)*INT(NATOMS,8)*
     1           INT(PAIRQ+PAIRL,8)+8_8*INT(NATOMS,8)*
     2           INT(NATOMS,8)
      CACHEBYTES=CACHEBYTES+24_8*INT(NATOMS,8)
      CACHEBYTES=CACHEBYTES+24_8*INT(NATOMS,8)
      CACHE_SINGLE=.FALSE.
      CACHEPRECVAL='0'
      CALL GET_ENVIRONMENT_VARIABLE(
     1     'MSSPEC_TREE_CACHE_SINGLE_PRECISION',CACHEPRECVAL,
     2     LENGTH=CACHEPRECLEN,STATUS=CACHEPRECSTAT)
      IF(CACHEPRECSTAT.EQ.0.AND.CACHEPRECLEN.GT.0) THEN
        IF(CACHEPRECVAL(1:1).EQ.'1') CACHE_SINGLE=.TRUE.
      ENDIF
      IF(CACHE_SINGLE) CACHEBYTES=8_8*INT(NATOMS,8)*
     1     INT(NATOMS,8)*INT(PAIRQ+PAIRL,8)+
     2     8_8*INT(NATOMS,8)*INT(NATOMS,8)+
     3     24_8*INT(NATOMS,8)+24_8*INT(NATOMS,8)
      CACHE_ENABLED=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_GEOMETRY_CACHE',
     1     CACHEVAL,LENGTH=CACHELEN,STATUS=CACHESTAT)
      IF(CACHESTAT.EQ.0.AND.CACHELEN.GT.0) THEN
        IF(CACHEVAL(1:1).EQ.'1') CACHE_ENABLED=.TRUE.
      ENDIF
C     Exact rotation/axial translation is the default action; set
C     MSSPEC_TREE_AXIAL_TRANSLATION=0 to force the direct Gaunt action.
      AXIAL_ENABLED=.TRUE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_AXIAL_TRANSLATION',
     1     AXIALVAL,LENGTH=AXIALLEN,STATUS=AXIALSTAT)
      IF(AXIALSTAT.EQ.0.AND.AXIALLEN.GT.0) THEN
        IF(AXIALVAL(1:1).EQ.'0') AXIAL_ENABLED=.FALSE.
      ENDIF
C     Read the pair-action switches once here (serial region), not per
C     pair inside the threaded loop.
      AXCHECK=0
      AXVARC=1
      CHKVAL0='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_AXIAL_VALIDATE',
     1     CHKVAL0,LENGTH=CHKLEN0,STATUS=CHKSTAT0)
      IF(CHKSTAT0.EQ.0.AND.CHKLEN0.GT.0) THEN
        IF(CHKVAL0(1:1).EQ.'1') AXCHECK=1
      ENDIF
      AXVSTR0=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_TREE_AXIAL_VARIANT',
     1     AXVSTR0,LENGTH=AXVLEN0,STATUS=AXVSTAT0)
      IF(AXVSTAT0.EQ.0.AND.AXVLEN0.GT.0) THEN
        READ(AXVSTR0,*,IOSTAT=AXVSTAT0) AXVARC
        IF(AXVSTAT0.NE.0) AXVARC=1
      ENDIF
      AXVARC=MAX(0,MIN(3,AXVARC))
C     Diagnostic-only same-build control: use the full-shell loop bounds.
      SHELL_OPT=1
      SHELLOPT_ENV='0'
      CALL GET_ENVIRONMENT_VARIABLE(
     1     'MSSPEC_TREE_AXIAL_FULL_LOOP_REFERENCE',SHELLOPT_ENV,
     2     LENGTH=SHELLOPT_LEN,STATUS=SHELLOPT_STATUS)
      IF(SHELLOPT_STATUS.EQ.0.AND.SHELLOPT_LEN.GT.0) THEN
        IF(SHELLOPT_ENV(1:1).EQ.'1') SHELL_OPT=0
      ENDIF
      CACHE_OK=.FALSE.
      IF(CACHE_ENABLED.AND.CACHEBYTES.LE.CACHELIMIT) THEN
        CACHE_OK=GEOMVALID.AND.OLDJE.EQ.JE.AND.
     1           OLDNATOMS.EQ.NATOMS.AND.OLDLMAX.EQ.LMAXMAX
        IF(CACHE_OK) THEN
          IF(OLDVK.NE.DCMPLX(VK(JE))) CACHE_OK=.FALSE.
          DO JATOM=1,NATOMS
            JTYP=ATOM_TYPE(JATOM)
            JNUM=ATOM_NUM(JATOM)
            JATL=NCORR(JNUM,JTYP)
            IF(OLDTYPE(JATOM).NE.JTYP.OR.OLDNUM(JATOM).NE.JNUM.OR.
     1         OLDLM(JATOM).NE.ATOM_LMAX(JATOM)) CACHE_OK=.FALSE.
            IF(OLDCOORD(1,JATOM).NE.DBLE(SYM_AT(1,JATL)).OR.
     1         OLDCOORD(2,JATOM).NE.DBLE(SYM_AT(2,JATL)).OR.
     2         OLDCOORD(3,JATOM).NE.DBLE(SYM_AT(3,JATL)))
     3         CACHE_OK=.FALSE.
          ENDDO
        ENDIF
        IF(.NOT.CACHE_OK) THEN
          GEOMVALID=.FALSE.
          IF(ALLOCATED(PAIRY)) DEALLOCATE(PAIRY)
          IF(ALLOCATED(PAIRH)) DEALLOCATE(PAIRH)
          IF(ALLOCATED(PAIRY_SP)) DEALLOCATE(PAIRY_SP)
          IF(ALLOCATED(PAIRH_SP)) DEALLOCATE(PAIRH_SP)
          IF(ALLOCATED(PAIRA)) DEALLOCATE(PAIRA)
          IF(ALLOCATED(OLDTYPE)) DEALLOCATE(OLDTYPE)
          IF(ALLOCATED(OLDNUM)) DEALLOCATE(OLDNUM)
          IF(ALLOCATED(OLDLM)) DEALLOCATE(OLDLM)
          IF(ALLOCATED(OLDCOORD)) DEALLOCATE(OLDCOORD)
          IF(CACHE_SINGLE) THEN
            ALLOCATE(PAIRY_SP(0:PAIRQ-1,NATOMS,NATOMS),STAT=IOS)
            IF(IOS.EQ.0) ALLOCATE(
     1           PAIRH_SP(0:PAIRLM,NATOMS,NATOMS),STAT=IOS)
          ELSE
            ALLOCATE(PAIRY(0:PAIRQ-1,NATOMS,NATOMS),STAT=IOS)
            IF(IOS.EQ.0) ALLOCATE(
     1           PAIRH(0:PAIRLM,NATOMS,NATOMS),STAT=IOS)
          ENDIF
          IF(IOS.EQ.0) ALLOCATE(PAIRA(NATOMS,NATOMS),STAT=IOS)
          IF(IOS.EQ.0) ALLOCATE(OLDTYPE(NATOMS),OLDNUM(NATOMS),
     1                          OLDLM(NATOMS),OLDCOORD(3,NATOMS),
     2                          STAT=IOS)
          IF(IOS.EQ.0) THEN
            IF(CACHE_SINGLE) THEN
              PAIRY_SP=CMPLX(0.,0.)
              PAIRH_SP=CMPLX(0.,0.)
            ELSE
              PAIRY=DCMPLX(0.D0,0.D0)
              PAIRH=DCMPLX(0.D0,0.D0)
            ENDIF
            PAIRA=0.D0
            DO JATOM=1,NATOMS
              JTYP=ATOM_TYPE(JATOM)
              JNUM=ATOM_NUM(JATOM)
              JATL=NCORR(JNUM,JTYP)
              OLDTYPE(JATOM)=JTYP
              OLDNUM(JATOM)=JNUM
              OLDLM(JATOM)=ATOM_LMAX(JATOM)
              OLDCOORD(1,JATOM)=DBLE(SYM_AT(1,JATL))
              OLDCOORD(2,JATOM)=DBLE(SYM_AT(2,JATL))
              OLDCOORD(3,JATOM)=DBLE(SYM_AT(3,JATL))
            ENDDO
            DO JATOM=1,NATOMS
              JTYP=ATOM_TYPE(JATOM)
              JNUM=ATOM_NUM(JATOM)
              JATL=NCORR(JNUM,JTYP)
              XJ=SYM_AT(1,JATL)
              YJ=SYM_AT(2,JATL)
              ZJ=SYM_AT(3,JATL)
              LMJ=ATOM_LMAX(JATOM)
              DO KATOM=1,NATOMS
                IF(KATOM.NE.JATOM) THEN
                  KTYP=ATOM_TYPE(KATOM)
                  KNUM=ATOM_NUM(KATOM)
                  KATL=NCORR(KNUM,KTYP)
                  LMK=ATOM_LMAX(KATOM)
                  XKJ=DBLE(SYM_AT(1,KATL)-XJ)
                  YKJ=DBLE(SYM_AT(2,KATL)-YJ)
                  ZKJ=DBLE(SYM_AT(3,KATL)-ZJ)
                  RKJ=DSQRT(XKJ*XKJ+YKJ*YKJ+ZKJ*ZKJ)
                  KRKJ=DBLE(VK(JE))*RKJ
                  ATTKJ=DEXP(-DIMAG(DCMPLX(VK(JE)))*RKJ)
                  EXPKJ=(XKJ+IC*YKJ)/RKJ
                  ZDKJ=ZKJ/RKJ
                  CALL SPH_HAR2(2*NL_M,ZDKJ,EXPKJ,YLM,LMJ+LMK)
                  IBESS=3
                  CALL BESPHE2(LMJ+LMK+1,IBESS,KRKJ,HL1)
                  PAIRA(JATOM,KATOM)=ATTKJ
                  DO L=0,LMJ+LMK
                    IF(CACHE_SINGLE) THEN
                      PAIRH_SP(L,JATOM,KATOM)=HL1(L)
                    ELSE
                      PAIRH(L,JATOM,KATOM)=HL1(L)
                    ENDIF
                    DO M=-L,L
                      PAIRLOC=L*L+L+M
                      IF(CACHE_SINGLE) THEN
                        PAIRY_SP(PAIRLOC,JATOM,KATOM)=YLM(L,M)
                      ELSE
                        PAIRY(PAIRLOC,JATOM,KATOM)=YLM(L,M)
                      ENDIF
                    ENDDO
                  ENDDO
                ENDIF
              ENDDO
            ENDDO
            OLDJE=JE
            OLDNATOMS=NATOMS
            OLDLMAX=LMAXMAX
            OLDVK=DCMPLX(VK(JE))
            GEOMVALID=.TRUE.
            CACHE_OK=.TRUE.
          ELSE
            IF(ALLOCATED(PAIRY)) DEALLOCATE(PAIRY)
            IF(ALLOCATED(PAIRH)) DEALLOCATE(PAIRH)
            IF(ALLOCATED(PAIRY_SP)) DEALLOCATE(PAIRY_SP)
            IF(ALLOCATED(PAIRH_SP)) DEALLOCATE(PAIRH_SP)
            IF(ALLOCATED(PAIRA)) DEALLOCATE(PAIRA)
            IF(ALLOCATED(OLDTYPE)) DEALLOCATE(OLDTYPE)
            IF(ALLOCATED(OLDNUM)) DEALLOCATE(OLDNUM)
            IF(ALLOCATED(OLDLM)) DEALLOCATE(OLDLM)
            IF(ALLOCATED(OLDCOORD)) DEALLOCATE(OLDCOORD)
          ENDIF
        ENDIF
      ELSE
        GEOMVALID=.FALSE.
        IF(ALLOCATED(PAIRY)) DEALLOCATE(PAIRY)
        IF(ALLOCATED(PAIRH)) DEALLOCATE(PAIRH)
        IF(ALLOCATED(PAIRY_SP)) DEALLOCATE(PAIRY_SP)
        IF(ALLOCATED(PAIRH_SP)) DEALLOCATE(PAIRH_SP)
        IF(ALLOCATED(PAIRA)) DEALLOCATE(PAIRA)
        IF(ALLOCATED(OLDTYPE)) DEALLOCATE(OLDTYPE)
        IF(ALLOCATED(OLDNUM)) DEALLOCATE(OLDNUM)
        IF(ALLOCATED(OLDLM)) DEALLOCATE(OLDLM)
        IF(ALLOCATED(OLDCOORD)) DEALLOCATE(OLDCOORD)
      ENDIF
      IF(PROFILE.EQ.1) WRITE(6,*)
     1  'TREE_ACTION_GEOMETRY_CACHE',CACHE_OK,CACHE_ENABLED,
     2  CACHEBYTES
      IF(PROFILE.EQ.1) WRITE(6,*)
     1  'TREE_ACTION_CACHE_SINGLE_PRECISION',CACHE_SINGLE
C
C     Give each thread complete target-atom rows.  This removes the
C     replicated N*NRHS*NTHREAD output slabs and the final reduction.
C     Source atoms are summed in their original order for each target.
      IF(USEMASK) THEN
        DO KATOM=1,NATOMS
          IF(SW_MASK(KATOM).EQ.1) THEN
            IROW0=ATOM_BASE(KATOM)+1
            IROW1=ATOM_BASE(KATOM)+ATOM_Q(KATOM)
            Y(IROW0:IROW1,1:NRHS)=DCMPLX(0.D0,0.D0)
          ENDIF
        ENDDO
      ELSE
        IROW0=ATOM_BASE(ILO)+1
        IROW1=ATOM_BASE(IHI)+ATOM_Q(IHI)
        Y(IROW0:IROW1,1:NRHS)=DCMPLX(0.D0,0.D0)
      ENDIF
C$OMP PARALLEL DEFAULT(SHARED) NUM_THREADS(NTHREAD)
C$OMP& PRIVATE(JATOM,KATOM,JTYP,JNUM,JATL,KTYP,KNUM,KATL,LMJ,LMK,
C$OMP& PAIRLOC,QJ,QK,JBASE,KBASE,JLOC,KLOC,LJ,LK,MJ,MK,L_MIN,L_MAX,
C$OMP& L,M,JLIN,KLIN,IRHS,IBESS,TLK,SUM_L,XJ,YJ,ZJ,XKJ,YKJ,ZKJ,
C$OMP& RKJ,KRKJ,ATTKJ,EXPKJ,ZDKJ,YLM,HL1)
C$OMP DO SCHEDULE(STATIC)
      DO KATOM=ILO,IHI
        IF(USEMASK) THEN
          IF(SW_MASK(KATOM).NE.1) CYCLE
        ENDIF
        KTYP=ATOM_TYPE(KATOM)
        KNUM=ATOM_NUM(KATOM)
        KBASE=ATOM_BASE(KATOM)
        QK=ATOM_Q(KATOM)
        LMK=ATOM_LMAX(KATOM)
        KATL=NCORR(KNUM,KTYP)
        DO JATOM=1,NATOMS
          JTYP=ATOM_TYPE(JATOM)
          JNUM=ATOM_NUM(JATOM)
          JBASE=ATOM_BASE(JATOM)
          QJ=ATOM_Q(JATOM)
          LMJ=ATOM_LMAX(JATOM)
          JATL=NCORR(JNUM,JTYP)
          XJ=SYM_AT(1,JATL)
          YJ=SYM_AT(2,JATL)
          ZJ=SYM_AT(3,JATL)
          IF(KATL.EQ.JATL) THEN
            DO JLOC=1,QJ
              JLIN=JBASE+JLOC
              KLIN=KBASE+JLOC
              DO IRHS=1,NRHS
                Y(KLIN,IRHS)=Y(KLIN,IRHS)+X(JLIN,IRHS)
              ENDDO
            ENDDO
          ELSE
            IF(CACHE_OK) THEN
              ATTKJ=PAIRA(JATOM,KATOM)
              DO L=0,LMJ+LMK
                IF(CACHE_SINGLE) THEN
                  HL1(L)=PAIRH_SP(L,JATOM,KATOM)
                ELSE
                  HL1(L)=PAIRH(L,JATOM,KATOM)
                ENDIF
                DO M=-L,L
                  PAIRLOC=L*L+L+M
                  IF(CACHE_SINGLE) THEN
                    YLM(L,M)=PAIRY_SP(PAIRLOC,JATOM,KATOM)
                  ELSE
                    YLM(L,M)=PAIRY(PAIRLOC,JATOM,KATOM)
                  ENDIF
                ENDDO
              ENDDO
            ELSE
              XKJ=DBLE(SYM_AT(1,KATL)-XJ)
              YKJ=DBLE(SYM_AT(2,KATL)-YJ)
              ZKJ=DBLE(SYM_AT(3,KATL)-ZJ)
              RKJ=DSQRT(XKJ*XKJ+YKJ*YKJ+ZKJ*ZKJ)
              KRKJ=DBLE(VK(JE))*RKJ
              ATTKJ=DEXP(-DIMAG(DCMPLX(VK(JE)))*RKJ)
              EXPKJ=(XKJ+IC*YKJ)/RKJ
              ZDKJ=ZKJ/RKJ
              CALL SPH_HAR2(2*NL_M,ZDKJ,EXPKJ,YLM,LMJ+LMK)
              IBESS=3
              CALL BESPHE2(LMJ+LMK+1,IBESS,KRKJ,HL1)
            ENDIF
            IF(AXIAL_ENABLED) THEN
              IF(CACHE_OK) THEN
                XKJ=DBLE(SYM_AT(1,KATL)-XJ)
                YKJ=DBLE(SYM_AT(2,KATL)-YJ)
                ZKJ=DBLE(SYM_AT(3,KATL)-ZJ)
                RKJ=DSQRT(XKJ*XKJ+YKJ*YKJ+ZKJ*ZKJ)
                KRKJ=DBLE(VK(JE))*RKJ
                ATTKJ=PAIRA(JATOM,KATOM)
              ENDIF
              CALL MS_AXIAL_PAIR_ACTION(JE,NRHS,LMJ,LMK,KTYP,
     1             JBASE,KBASE,QMAX,NGCACHE,GNTAB,X,Y,KRKJ,
     2             ATTKJ,XKJ,YKJ,ZKJ,SHELL_OPT)
            ELSE
            JLOC=0
            DO LJ=0,LMJ
              DO MJ=-LJ,LJ
                JLOC=JLOC+1
                JLIN=JBASE+JLOC
                KLOC=0
                DO LK=0,LMK
                  L_MIN=ABS(LK-LJ)
                  L_MAX=LK+LJ
                  TLK=DCMPLX(TL(LK,1,KTYP,JE))
                  DO MK=-LK,LK
                    KLOC=KLOC+1
                    KLIN=KBASE+KLOC
                    SUM_L=DCMPLX(0.D0,0.D0)
                    DO L=L_MIN,L_MAX,2
                      M=MJ-MK
                      IF(ABS(M).LE.L) THEN
                        SUM_L=SUM_L+(IC**L)*HL1(L)*
     1                       YLM(L,M)*GNTAB(L,JLOC,KLOC)
                      ENDIF
                    ENDDO
                    SUM_L=-TLK*SUM_L*ATTKJ*4.D0*PI*IC
                    DO IRHS=1,NRHS
                      Y(KLIN,IRHS)=Y(KLIN,IRHS)+
     1                    SUM_L*X(JLIN,IRHS)
                    ENDDO
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDDO
C$OMP END DO
C$OMP END PARALLEL
      DEALLOCATE(ATOM_TYPE,ATOM_NUM,ATOM_BASE,ATOM_Q,ATOM_LMAX)
      IF(PROFILE.EQ.1) THEN
        CALL SYSTEM_CLOCK(CLOCK1)
        ACTION_SEC=DBLE(CLOCK1-CLOCK0)/DBLE(CLOCK_RATE)
        WRITE(6,*) 'TREE_ACTION_PROFILE_SECONDS',ACTION_SEC
      ENDIF
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_AXIAL_PAIR_ACTION(JE,NRHS,LMS,LMT,KTYP,
     1                                JBASE,KBASE,QMAX,NGCACHE,
     2                                GNTAB,X,Y,KR,ATT,DX,DY,DZ,
     3                                SHELL_ONLY)
C
C   Exact rotation--axial-translation--inverse-rotation action for one
C   directed spherical, non-spin pair.  The direct path remains default.
C   This prototype uses the repository's DJMN2 Wigner-d recurrence.
C
      USE DIM_MOD
      USE TRANS_MOD
      INTEGER JE,NRHS,LMS,LMT,KTYP,JBASE,KBASE,QMAX,NGCACHE
      INTEGER SHELL_ONLY
      INTEGER QS,QT,LS,LT,MS,MT,L,M,JS,KT,IS,IT,IRHS
      INTEGER JOFF,KOFF,JIDX,KIDX,LMAXROT,AXVAR,AXSTAT,AXLEN
      COMPLEX*16 X(LINMAX*NATCLU_M,NRHS)
      COMPLEX*16 Y(LINMAX*NATCLU_M,NRHS)
      REAL*8 GNTAB(0:NGCACHE,QMAX,QMAX)
      REAL*8 KR,ATT,DX,DY,DZ,THETA,PHI,PI
      REAL RLM(-NL_M+1:NL_M-1,-NL_M+1:NL_M-1,0:NL_M-1)
      COMPLEX*16, ALLOCATABLE :: DS(:,:),DT(:,:),XR(:,:),YR(:,:)
      COMPLEX*16, ALLOCATABLE :: YTMP(:,:),YDIR(:,:)
      COMPLEX*16 H(0:2*NL_M)
      COMPLEX*16 YLM(0:2*NL_M,-2*NL_M:2*NL_M),EXPKJ
      COMPLEX*16 PHASE,COEF,TLK,IC,ZPHI
      COMPLEX*16 DIFFN,DENOM,SUM_L
      LOGICAL CHECKAXIAL
      CHARACTER*1 CHECKVAL
      CHARACTER*8 AXVARSTR
      INTEGER AXCHECK,AXVARC
      COMMON /MSAXENV/ AXCHECK,AXVARC
      EXTERNAL DJMN2
      DATA PI /3.14159265358979323846D0/
      DATA IC /(0.D0,1.D0)/
C
      QS=(LMS+1)*(LMS+1)
      QT=(LMT+1)*(LMT+1)
      CHECKAXIAL=(AXCHECK.EQ.1)
      IF(CHECKAXIAL.AND.KBASE.EQ.0.AND.JBASE.GT.0.AND.
     1   JBASE.LT.2*QMAX) ALLOCATE(YTMP(QT,NRHS),YDIR(QT,NRHS))
      AXVAR=AXVARC
      LMAXROT=MAX(LMS,LMT)
      THETA=DACOS(MAX(-1.D0,MIN(1.D0,DZ/
     1       DSQRT(DX*DX+DY*DY+DZ*DZ))))
      PHI=DATAN2(DY,DX)
      ALLOCATE(DS(QS,QS),DT(QT,QT),XR(QS,NRHS),YR(QT,NRHS))
      DS=DCMPLX(0.D0,0.D0)
      DT=DCMPLX(0.D0,0.D0)
C
C     D_l(m_out,m_in)=exp(+i*m_out*phi) d_l(m_out,m_in,+theta).
C     This is the convention verified against the direct Gaunt expansion.
      DO LS=0,LMS
        IF(MOD(AXVAR,2).EQ.0) THEN
          CALL DJMN2(REAL(-THETA),RLM,LS,0)
        ELSE
          CALL DJMN2(REAL(THETA),RLM,LS,0)
        ENDIF
        JOFF=LS*LS
        DO MS=-LS,LS
          IF(AXVAR.LT.2) THEN
            ZPHI=EXP(DCMPLX(0.D0,DBLE(MS)*PHI))
          ELSE
            ZPHI=EXP(DCMPLX(0.D0,-DBLE(MS)*PHI))
          ENDIF
          DO MT=-LS,LS
            JS=JOFF+MS+LS+1
            KT=JOFF+MT+LS+1
            DS(JS,KT)=ZPHI*DBLE(RLM(MT,MS,LS))
          ENDDO
        ENDDO
      ENDDO
      DO LT=0,LMT
        IF(MOD(AXVAR,2).EQ.0) THEN
          CALL DJMN2(REAL(-THETA),RLM,LT,0)
        ELSE
          CALL DJMN2(REAL(THETA),RLM,LT,0)
        ENDIF
        KOFF=LT*LT
        DO MS=-LT,LT
          IF(AXVAR.LT.2) THEN
            ZPHI=EXP(DCMPLX(0.D0,DBLE(MS)*PHI))
          ELSE
            ZPHI=EXP(DCMPLX(0.D0,-DBLE(MS)*PHI))
          ENDIF
          DO MT=-LT,LT
            JS=KOFF+MS+LT+1
            KT=KOFF+MT+LT+1
            DT(JS,KT)=ZPHI*DBLE(RLM(MT,MS,LT))
          ENDDO
        ENDDO
      ENDDO
C
C     Rotate source vector with D_source^T.
      IF(SHELL_ONLY.EQ.1) THEN
        DO IRHS=1,NRHS
          DO LS=0,LMS
            JOFF=LS*LS
            DO MS=-LS,LS
              JS=JOFF+MS+LS+1
              XR(JS,IRHS)=DCMPLX(0.D0,0.D0)
              DO MT=-LS,LS
                IS=JOFF+MT+LS+1
                XR(JS,IRHS)=XR(JS,IRHS)+DS(IS,JS)*
     1                        X(JBASE+IS,IRHS)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO IRHS=1,NRHS
          DO JS=1,QS
            XR(JS,IRHS)=DCMPLX(0.D0,0.D0)
            DO IS=1,QS
              XR(JS,IRHS)=XR(JS,IRHS)+DS(IS,JS)*
     1                    X(JBASE+IS,IRHS)
            ENDDO
          ENDDO
        ENDDO
      ENDIF
C
C     Axial pair block: only equal m couples for z-directed translation.
      CALL BESPHE2(LMS+LMT+1,3,KR,H)
      YR=DCMPLX(0.D0,0.D0)
      IF(SHELL_ONLY.EQ.1) THEN
        DO LT=0,LMT
          TLK=DCMPLX(TL(LT,1,KTYP,JE))
          KOFF=LT*LT
          DO MT=-LT,LT
            KT=KOFF+MT+LT+1
            DO LS=0,LMS
              JOFF=LS*LS
              IF(ABS(MT).LE.LS) THEN
                JS=JOFF+MT+LS+1
                COEF=DCMPLX(0.D0,0.D0)
                DO L=ABS(LS-LT),LS+LT,2
                  COEF=COEF+(IC**L)*H(L)*
     1              DSQRT(DBLE(2*L+1)/(4.D0*PI))*
     2              GNTAB(L,JS,KT)
                ENDDO
                COEF=-TLK*COEF*ATT*4.D0*PI*IC
                DO IRHS=1,NRHS
                  YR(KT,IRHS)=YR(KT,IRHS)+COEF*XR(JS,IRHS)
                ENDDO
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO LT=0,LMT
          TLK=DCMPLX(TL(LT,1,KTYP,JE))
          KOFF=LT*LT
          DO MT=-LT,LT
            KT=KOFF+MT+LT+1
            DO LS=0,LMS
              JOFF=LS*LS
              DO MS=-LS,LS
                IF(MS.EQ.MT) THEN
                  JS=JOFF+MS+LS+1
                  COEF=DCMPLX(0.D0,0.D0)
                  DO L=ABS(LS-LT),LS+LT,2
                    COEF=COEF+(IC**L)*H(L)*
     1                DSQRT(DBLE(2*L+1)/(4.D0*PI))*
     2                GNTAB(L,JS,KT)
                  ENDDO
                  COEF=-TLK*COEF*ATT*4.D0*PI*IC
                  DO IRHS=1,NRHS
                    YR(KT,IRHS)=YR(KT,IRHS)+COEF*XR(JS,IRHS)
                  ENDDO
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF
C
C     Rotate target vector back with conjugate(D_target).
      IF(ALLOCATED(YTMP)) THEN
        DO IRHS=1,NRHS
          DO LT=0,LMT
            KOFF=LT*LT
            DO MT=-LT,LT
              KT=KOFF+MT+LT+1
              YTMP(KT,IRHS)=DCMPLX(0.D0,0.D0)
              DO MS=-LT,LT
                JS=KOFF+MS+LT+1
                YTMP(KT,IRHS)=YTMP(KT,IRHS)+
     1                      DCONJG(DT(KT,JS))*YR(JS,IRHS)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        YDIR=DCMPLX(0.D0,0.D0)
        EXPKJ=DCMPLX(DX,DY)/DSQRT(DX*DX+DY*DY+DZ*DZ)
        CALL SPH_HAR2(2*NL_M,DZ/DSQRT(DX*DX+DY*DY+DZ*DZ),
     1                EXPKJ,YLM,LMS+LMT)
        DO LT=0,LMT
          TLK=DCMPLX(TL(LT,1,KTYP,JE))
          KOFF=LT*LT
          DO MT=-LT,LT
            KT=KOFF+MT+LT+1
            DO LS=0,LMS
              JOFF=LS*LS
              DO MS=-LS,LS
                JS=JOFF+MS+LS+1
                SUM_L=DCMPLX(0.D0,0.D0)
                DO L=ABS(LS-LT),LS+LT,2
                  M=MS-MT
                  IF(ABS(M).LE.L) SUM_L=SUM_L+(IC**L)*H(L)*
     1                 YLM(L,M)*GNTAB(L,JS,KT)
                ENDDO
                SUM_L=-TLK*SUM_L*ATT*4.D0*PI*IC
                DO IRHS=1,NRHS
                  YDIR(KT,IRHS)=YDIR(KT,IRHS)+
     1                          SUM_L*X(JBASE+JS,IRHS)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        DIFFN=DCMPLX(0.D0,0.D0)
        DENOM=DCMPLX(0.D0,0.D0)
        DO IRHS=1,NRHS
          DO KT=1,QT
            DIFFN=DIFFN+DCONJG(YTMP(KT,IRHS)-YDIR(KT,IRHS))*
     1                     (YTMP(KT,IRHS)-YDIR(KT,IRHS))
            DENOM=DENOM+DCONJG(YDIR(KT,IRHS))*YDIR(KT,IRHS)
          ENDDO
        ENDDO
        WRITE(6,*) 'AXIAL_PAIR_RELERR',DSQRT(DBLE(DIFFN)) /
     1       MAX(DSQRT(DBLE(DENOM)),1.D-300),LMS,LMT,KR
        DEALLOCATE(YTMP,YDIR)
      ENDIF
      IF(SHELL_ONLY.EQ.1) THEN
        DO IRHS=1,NRHS
          DO LT=0,LMT
            KOFF=LT*LT
            DO MT=-LT,LT
              KT=KOFF+MT+LT+1
              COEF=DCMPLX(0.D0,0.D0)
              DO MS=-LT,LT
                JS=KOFF+MS+LT+1
                COEF=COEF+DCONJG(DT(KT,JS))*YR(JS,IRHS)
              ENDDO
              Y(KBASE+KT,IRHS)=Y(KBASE+KT,IRHS)+COEF
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO IRHS=1,NRHS
          DO KT=1,QT
            COEF=DCMPLX(0.D0,0.D0)
            DO JS=1,QT
              COEF=COEF+DCONJG(DT(KT,JS))*YR(JS,IRHS)
            ENDDO
            Y(KBASE+KT,IRHS)=Y(KBASE+KT,IRHS)+COEF
          ENDDO
        ENDDO
      ENDIF
      DEALLOCATE(DS,DT,XR,YR)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_GMRES_BATCH(JE,N,NRHS,B,X,RTOL,MAXIT,ITERS,
     1                          INFO,RESID)
C
C   Independent restarted GMRES solves share each streamed operator pass.
C
      USE DIM_MOD
      USE, INTRINSIC :: IEEE_ARITHMETIC
      INTEGER MMAX
      PARAMETER(MMAX=40)
      INTEGER JE,N,NRHS,MAXIT,ITERS(NRHS),INFO(NRHS)
      INTEGER I,J,IRHS,K(NRHS),INFO2,LWORK,IRESTART,NCYCLE,NACTIVE
      INTEGER ACTIVE(NRHS)
      COMPLEX*16 B(N,NRHS),X(N,NRHS),WORK(8192)
      COMPLEX*16 ZDOTC
      EXTERNAL ZDOTC
      COMPLEX*16, ALLOCATABLE :: V(:,:,:),H(:,:,:),G(:,:)
      COMPLEX*16, ALLOCATABLE :: R(:,:),W(:,:),AX(:,:),VB(:,:)
      REAL*8 RTOL,RESID(NRHS),BNORM(NRHS),BETA,WNORM
C
      ALLOCATE(V(N,MMAX+1,NRHS),H(MMAX+1,MMAX,NRHS))
      ALLOCATE(G(MMAX+1,NRHS),R(N,NRHS),W(N,NRHS))
      ALLOCATE(AX(N,NRHS),VB(N,NRHS))
      X=DCMPLX(0.D0,0.D0)
      H=DCMPLX(0.D0,0.D0)
      G=DCMPLX(0.D0,0.D0)
      DO IRHS=1,NRHS
        ITERS(IRHS)=0
        INFO(IRHS)=1
        BNORM(IRHS)=DSQRT(SUM(ABS(B(:,IRHS))**2))
        RESID(IRHS)=1.D0
        IF(.NOT.IEEE_IS_FINITE(BNORM(IRHS))) INFO(IRHS)=3
        IF(BNORM(IRHS).EQ.0.D0) THEN
          INFO(IRHS)=0
          RESID(IRHS)=0.D0
        ENDIF
      ENDDO
      IF(MAXIT.LE.0) GOTO 900
      LWORK=8192
      NCYCLE=(MAXIT+MMAX-1)/MMAX
      DO IRESTART=1,NCYCLE
        IF(ALL(INFO.NE.1)) EXIT
        IF(IRESTART.EQ.1) THEN
          R=B
        ELSE
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,AX)
          R=B-AX
        ENDIF
        DO IRHS=1,NRHS
          ACTIVE(IRHS)=0
          K(IRHS)=0
          IF(INFO(IRHS).EQ.1.AND.ITERS(IRHS).LT.MAXIT) THEN
            BETA=DSQRT(SUM(ABS(R(:,IRHS))**2))
            RESID(IRHS)=BETA/BNORM(IRHS)
            IF(.NOT.IEEE_IS_FINITE(RESID(IRHS))) THEN
              INFO(IRHS)=3
            ELSEIF(RESID(IRHS).LE.RTOL) THEN
              INFO(IRHS)=0
            ELSE
              ACTIVE(IRHS)=1
              V(:,1,IRHS)=R(:,IRHS)/BETA
              H(:,:,IRHS)=DCMPLX(0.D0,0.D0)
              G(:,IRHS)=DCMPLX(0.D0,0.D0)
              G(1,IRHS)=DCMPLX(BETA,0.D0)
            ENDIF
          ENDIF
        ENDDO
        DO J=1,MMAX
          VB=DCMPLX(0.D0,0.D0)
          NACTIVE=0
          DO IRHS=1,NRHS
            IF(ACTIVE(IRHS).EQ.1.AND.
     1         ITERS(IRHS).LT.MAXIT) THEN
              VB(:,IRHS)=V(:,J,IRHS)
              NACTIVE=NACTIVE+1
            ENDIF
          ENDDO
          IF(NACTIVE.EQ.0) EXIT
          CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,VB,W)
          DO IRHS=1,NRHS
            IF(ACTIVE(IRHS).EQ.1.AND.
     1         ITERS(IRHS).LT.MAXIT) THEN
              DO I=1,J
                H(I,J,IRHS)=ZDOTC(N,V(:,I,IRHS),1,
     1                              W(:,IRHS),1)
                W(:,IRHS)=W(:,IRHS)-H(I,J,IRHS)*V(:,I,IRHS)
              ENDDO
              WNORM=DSQRT(SUM(ABS(W(:,IRHS))**2))
              IF(.NOT.IEEE_IS_FINITE(WNORM)) THEN
                INFO(IRHS)=3
                ACTIVE(IRHS)=0
              ELSE
                H(J+1,J,IRHS)=DCMPLX(WNORM,0.D0)
                K(IRHS)=J
                ITERS(IRHS)=ITERS(IRHS)+1
                IF(WNORM.LE.1.D-14) THEN
                  ACTIVE(IRHS)=0
                ELSE
                  V(:,J+1,IRHS)=W(:,IRHS)/WNORM
                ENDIF
              ENDIF
            ENDIF
          ENDDO
        ENDDO
        DO IRHS=1,NRHS
          IF(K(IRHS).GT.0.AND.INFO(IRHS).EQ.1) THEN
            CALL ZGELS('N',K(IRHS)+1,K(IRHS),1,H(1,1,IRHS),
     1           MMAX+1,G(1,IRHS),MMAX+1,WORK,LWORK,INFO2)
            IF(INFO2.NE.0) THEN
              INFO(IRHS)=2
            ELSE
              DO I=1,N
                DO J=1,K(IRHS)
                  X(I,IRHS)=X(I,IRHS)+
     1                       V(I,J,IRHS)*G(J,IRHS)
                ENDDO
              ENDDO
            ENDIF
          ENDIF
        ENDDO
        CALL MS_MATRIX_ACTION_BLOCK(JE,N,NRHS,X,AX)
        DO IRHS=1,NRHS
          IF(INFO(IRHS).EQ.1) THEN
            R(:,IRHS)=B(:,IRHS)-AX(:,IRHS)
            RESID(IRHS)=DSQRT(SUM(ABS(R(:,IRHS))**2))/BNORM(IRHS)
            IF(.NOT.IEEE_IS_FINITE(RESID(IRHS))) THEN
              INFO(IRHS)=3
            ELSEIF(RESID(IRHS).LE.RTOL) THEN
              INFO(IRHS)=0
            ENDIF
          ENDIF
        ENDDO
      ENDDO
  900 CONTINUE
      DEALLOCATE(V,H,G,R,W,AX,VB)
      RETURN
      END
