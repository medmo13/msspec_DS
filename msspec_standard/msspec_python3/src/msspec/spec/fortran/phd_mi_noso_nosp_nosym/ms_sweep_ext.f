C=======================================================================
C
      SUBROUTINE MS_SWEEP_EXT(JE,N,NRHS,B,LDB,ORDER,BETA,RESTOL,MAXORD,
     1                        NAT,ATYP,ABASE,AQ,NG,GMEM,GSTART,NMEM,
     2                        IDEV,INFO)
C
C   Domain sweep of MS_SWEEP_GRP in the external library
C   libmsspec_sweep_gpu.so (gpu/ms_sweep_gpu.cu): IDEV=1 on the GPU,
C   IDEV=0 on the CPU with stored matrix rows. This routine prepares
C   the pair data (spherical harmonics, Hankel functions, Gaunt table,
C   T-matrix) that define every matrix element, then calls the library.
C   MSSPEC_SWEEP_LIB     path of the library
C   MSSPEC_SWEEP_PRECISION  'single' (default), 'tf32', 'fp16' or
C                           'bf16': format of the stored rows;
C                           'double': on the CPU only
C   INFO as in MS_SWEEP_GRP. A library failure stops the run.
C
      USE, INTRINSIC :: ISO_C_BINDING
      USE DIM_MOD
      USE COOR_MOD
      USE TRANS_MOD
C
      INTEGER JE,N,NRHS,LDB,ORDER,MAXORD,NAT,NG,NMEM,IDEV,INFO
      REAL*8 BETA,RESTOL
      COMPLEX*16 B(LDB,*)
      INTEGER ATYP(NAT),ABASE(NAT),AQ(NAT),GMEM(NMEM),GSTART(NG+1)
C
      ABSTRACT INTERFACE
        INTEGER(C_INT) FUNCTION SWEEP_FUN(DEVICE,IFMT,NAT,N,NRHS,LDB,
     1    LM,NTYPE,AQ,ATYP,ABASE,TL,GNT,YP,HP,NG,GMEM,GSTART,ORDER,
     2    BETA,RESTOL,MAXORD,B,RES,INFO) BIND(C)
          IMPORT C_INT,C_DOUBLE,C_PTR
          INTEGER(C_INT), VALUE :: DEVICE,IFMT,NAT,N,NRHS,LDB,LM,NTYPE
          TYPE(C_PTR), VALUE :: AQ,ATYP,ABASE,TL,GNT,YP,HP,GMEM,GSTART
          INTEGER(C_INT), VALUE :: NG,ORDER,MAXORD
          REAL(C_DOUBLE), VALUE :: BETA,RESTOL
          TYPE(C_PTR), VALUE :: B
          REAL(C_DOUBLE) :: RES
          INTEGER(C_INT) :: INFO
        END FUNCTION SWEEP_FUN
      END INTERFACE
      INTERFACE
        TYPE(C_PTR) FUNCTION DLOPEN(NAME,MODE) BIND(C,NAME='dlopen')
          IMPORT C_PTR,C_CHAR,C_INT
          CHARACTER(KIND=C_CHAR) :: NAME(*)
          INTEGER(C_INT), VALUE :: MODE
        END FUNCTION DLOPEN
        TYPE(C_FUNPTR) FUNCTION DLSYM(HANDLE,NAME) BIND(C,NAME='dlsym')
          IMPORT C_PTR,C_FUNPTR,C_CHAR
          TYPE(C_PTR), VALUE :: HANDLE
          CHARACTER(KIND=C_CHAR) :: NAME(*)
        END FUNCTION DLSYM
      END INTERFACE
C
      PROCEDURE(SWEEP_FUN), POINTER :: SWEEP
      TYPE(C_PTR) :: HANDLE
      TYPE(C_FUNPTR) :: SYMBOL
      CHARACTER*1024 LIB
      CHARACTER*16 PREC
      INTEGER LLIB,ISTAT,LM,NL,NLQ,Q,JT,ID,IS,L,M,LD,LS,IFMT,IRC
      INTEGER LK,LJ,MK,MJ,IK,IJ
      INTEGER, ALLOCATABLE, TARGET :: IAQ(:),IATYP(:),IABASE(:)
      INTEGER, ALLOCATABLE, TARGET :: IGMEM(:),IGSTART(:)
      COMPLEX*16, ALLOCATABLE, TARGET :: TLA(:,:),YP(:,:,:),HP(:,:,:)
      COMPLEX*16, ALLOCATABLE, TARGET :: BW(:,:)
      REAL*8, ALLOCATABLE, TARGET :: GTAB(:,:,:)
      COMPLEX*16 HL1(0:2*NL_M),YLM(0:2*NL_M,-2*NL_M:2*NL_M),IC,EXPKJ
      REAL*8 PI,ATTKJ,XKJ,YKJ,ZKJ,RKJ,ZDKJ,KRKJ,GNT(0:N_GAUNT),RES
      INTEGER(C_INT) CINFO
      DATA PI /3.1415926535898D0/
C
      IC=DCMPLX(0.D0,1.D0)
      LIB=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_LIB',LIB,
     1     LENGTH=LLIB,STATUS=ISTAT)
      IF(ISTAT.NE.0.OR.LLIB.LE.0) THEN
        WRITE(6,*) 'MS_SWEEP_EXT: MSSPEC_SWEEP_LIB is not set'
        STOP 95
      ENDIF
C     RTLD_NOW = 2
      HANDLE=DLOPEN(TRIM(LIB)//C_NULL_CHAR,2_C_INT)
      IF(.NOT.C_ASSOCIATED(HANDLE)) THEN
        WRITE(6,*) 'MS_SWEEP_EXT: cannot load ',TRIM(LIB)
        STOP 95
      ENDIF
      SYMBOL=DLSYM(HANDLE,'ms_sweep_ext'//C_NULL_CHAR)
      IF(.NOT.C_ASSOCIATED(SYMBOL)) THEN
        WRITE(6,*) 'MS_SWEEP_EXT: symbol ms_sweep_ext not found'
        STOP 95
      ENDIF
      CALL C_F_PROCPOINTER(SYMBOL,SWEEP)
      PREC=' '
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_PRECISION',PREC,
     1     STATUS=ISTAT)
      IF(ISTAT.NE.0) PREC='single'
      IFMT=-1
      IF(PREC.EQ.'single') IFMT=0
      IF(PREC.EQ.'tf32') IFMT=1
      IF(PREC.EQ.'fp16') IFMT=2
      IF(PREC.EQ.'bf16') IFMT=3
      IF(PREC.EQ.'double'.AND.IDEV.EQ.0) IFMT=4
      IF(IFMT.LT.0) THEN
        WRITE(6,*) 'MS_SWEEP_EXT: unknown precision ',PREC
        STOP 95
      ENDIF
C
      LM=0
      DO JT=1,N_PROT
        LM=MAX(LM,LMAX(JT,JE))
      ENDDO
      Q=(LM+1)*(LM+1)
      NL=2*LM+1
      NLQ=NL*NL
      ALLOCATE(IAQ(NAT),IATYP(NAT),IABASE(NAT),IGMEM(NMEM),
     1         IGSTART(NG+1),TLA(0:LM,N_PROT),BW(LDB,NRHS))
      IAQ=AQ
      IATYP=ATYP
      IABASE=ABASE
      IGMEM=GMEM
      IGSTART=GSTART
      TLA=DCMPLX(0.D0,0.D0)
      DO JT=1,N_PROT
        DO L=0,LMAX(JT,JE)
          TLA(L,JT)=DCMPLX(TL(L,1,JT,JE))
        ENDDO
      ENDDO
C     Gaunt table GTAB(L,row index,column index)
      ALLOCATE(GTAB(0:NL-1,Q,Q))
      GTAB=0.D0
      DO LJ=0,LM
        DO MJ=-LJ,LJ
          IJ=LJ*LJ+LJ+MJ+1
          DO LK=0,LM
            DO MK=-LK,LK
              IK=LK*LK+LK+MK+1
              CALL GAUNT2(LK,MK,LJ,MJ,GNT)
              DO L=ABS(LK-LJ),LK+LJ,2
                GTAB(L,IK,IJ)=GNT(L)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C     pair data: YP(L*L+L+M,dest,source), HP(L,dest,source)
      ALLOCATE(YP(0:NLQ-1,NAT,NAT),HP(0:NL-1,NAT,NAT),STAT=ISTAT)
      IF(ISTAT.NE.0) THEN
        WRITE(6,*) 'MS_SWEEP_EXT: no memory for the pair data'
        STOP 95
      ENDIF
      YP=DCMPLX(0.D0,0.D0)
      HP=DCMPLX(0.D0,0.D0)
      DO IS=1,NAT
        DO ID=1,NAT
          IF(ID.NE.IS) THEN
            LD=NINT(DSQRT(DBLE(AQ(ID))))-1
            LS=NINT(DSQRT(DBLE(AQ(IS))))-1
            CALL MS_SWEEP_XYZ(ID,IS,N_PROT,XKJ,YKJ,ZKJ)
            RKJ=DSQRT(XKJ*XKJ+YKJ*YKJ+ZKJ*ZKJ)
            KRKJ=DBLE(VK(JE))*RKJ
            ATTKJ=DEXP(-DIMAG(DCMPLX(VK(JE)))*RKJ)
            EXPKJ=(XKJ+IC*YKJ)/RKJ
            ZDKJ=ZKJ/RKJ
            CALL SPH_HAR2(2*NL_M,ZDKJ,EXPKJ,YLM,LD+LS)
            CALL BESPHE2(LD+LS+1,3,KRKJ,HL1)
            DO L=0,LD+LS
              HP(L,ID,IS)=(IC**L)*HL1(L)*ATTKJ*4.D0*PI*IC
              DO M=-L,L
                YP(L*L+L+M,ID,IS)=YLM(L,M)
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ENDDO
      BW(1:LDB,1:NRHS)=B(1:LDB,1:NRHS)
      RES=0.D0
      CINFO=0
      CALL FLUSH(6)
      IRC=SWEEP(IDEV,IFMT,NAT,N,NRHS,LDB,LM,N_PROT,C_LOC(IAQ),
     1          C_LOC(IATYP),C_LOC(IABASE),C_LOC(TLA),C_LOC(GTAB),
     2          C_LOC(YP),C_LOC(HP),NG,C_LOC(IGMEM),C_LOC(IGSTART),
     3          ORDER,BETA,RESTOL,MAXORD,C_LOC(BW),RES,CINFO)
      IF(IRC.NE.0) THEN
        WRITE(6,*) 'MS_SWEEP_EXT: library failed, code =',IRC
        STOP 95
      ENDIF
      INFO=CINFO
      IF(INFO.EQ.0) B(1:N,1:NRHS)=BW(1:N,1:NRHS)
      DEALLOCATE(IAQ,IATYP,IABASE,IGMEM,IGSTART,TLA,BW,GTAB,YP,HP)
      RETURN
      END

C=======================================================================
C
      SUBROUTINE MS_SWEEP_XYZ(ID,IS,NTYP,X,Y,Z)
C
C   Vector from atom IS to atom ID (global atom numbers, ordered by
C   prototypical type), computed as in MS_TREE_PAIR_BLOCK.
C
      USE DIM_MOD
      USE COOR_MOD
      INTEGER ID,IS,NTYP,JT,I0,KD,KS
      REAL*8 X,Y,Z
      I0=0
      KD=0
      KS=0
      DO JT=1,NTYP
        IF(ID.GT.I0.AND.ID.LE.I0+NATYP(JT)) KD=NCORR(ID-I0,JT)
        IF(IS.GT.I0.AND.IS.LE.I0+NATYP(JT)) KS=NCORR(IS-I0,JT)
        I0=I0+NATYP(JT)
      ENDDO
      X=DBLE(SYM_AT(1,KD)-SYM_AT(1,KS))
      Y=DBLE(SYM_AT(2,KD)-SYM_AT(2,KS))
      Z=DBLE(SYM_AT(3,KD)-SYM_AT(3,KS))
      RETURN
      END
