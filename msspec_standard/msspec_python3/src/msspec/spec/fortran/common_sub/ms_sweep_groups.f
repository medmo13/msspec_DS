C
C=======================================================================
C
      SUBROUTINE MS_SWEEP_GROUPS(NAT,AXYZ,G,NG,GMEM,GSTART)
C
C   Outward domain decomposition from geometry only, shared by the PED
C   sweep (MS_SWEEP_GRP) and the sweep matrix of EIG (EIG_SWEEP_MATRIX).
C   Atom 1 is the emitter.  Each group starts at the unassigned atom
C   nearest to the emitter and grows by the atom with the largest sum
C   of 1/r to the current members, up to G atoms.
C   Ties (distances within 1e-6, scores within a relative 1e-9) are
C   broken by the lexicographic order of the emitter-relative
C   coordinates rounded to 1e-4, so the groups do not depend on the
C   atom order or on rounding noise.  MSSPEC_SWEEP_LEGACY_TIES=1 gives
C   the old rule (lowest atom index wins).
C   On return: NG groups, GMEM holds the members group by group (sorted
C   by atom index inside a group), GSTART(IG) is the first position of
C   group IG and GSTART(NG+1)=NAT+1.
C
      INTEGER NAT,G,NG,GMEM(NAT),GSTART(NAT+1)
      REAL*8 AXYZ(3,NAT)
C
      INTEGER, ALLOCATABLE :: KEY(:,:),ASSIGNED(:)
      REAL*8, ALLOCATABLE :: D0(:),SCORE(:)
      INTEGER IA,ISEED,INEXT,NMEM,NLEFT,ITMP,JJ,LENTIE,STATIE
      LOGICAL LEGACY,TAKE,MS_KEYLT
      CHARACTER*8 TIEVAL
      REAL*8 DX,DY,DZ,BEST,DMIN,TOLS
C
      ALLOCATE(KEY(3,NAT),ASSIGNED(NAT),D0(NAT),SCORE(NAT))
      DO IA=1,NAT
        DX=AXYZ(1,IA)-AXYZ(1,1)
        DY=AXYZ(2,IA)-AXYZ(2,1)
        DZ=AXYZ(3,IA)-AXYZ(3,1)
        D0(IA)=DSQRT(DX*DX+DY*DY+DZ*DZ)
        KEY(1,IA)=NINT(1.D4*DX)
        KEY(2,IA)=NINT(1.D4*DY)
        KEY(3,IA)=NINT(1.D4*DZ)
        ASSIGNED(IA)=0
      ENDDO
      LEGACY=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_SWEEP_LEGACY_TIES',TIEVAL,
     1     LENGTH=LENTIE,STATUS=STATIE)
      IF(STATIE.EQ.0.AND.LENTIE.GT.0) THEN
        IF(TIEVAL(1:1).EQ.'1') LEGACY=.TRUE.
      ENDIF
      NG=0
      NMEM=0
      NLEFT=NAT
      GSTART(1)=1
      DO WHILE(NLEFT.GT.0)
        ISEED=0
        DMIN=1.D300
        DO IA=1,NAT
          IF(ASSIGNED(IA).EQ.0) THEN
            IF(ISEED.EQ.0) THEN
              TAKE=.TRUE.
            ELSEIF(LEGACY) THEN
              TAKE=D0(IA).LT.DMIN
            ELSEIF(D0(IA).LT.DMIN-1.D-6) THEN
              TAKE=.TRUE.
            ELSEIF(ABS(D0(IA)-DMIN).LE.1.D-6) THEN
              TAKE=MS_KEYLT(KEY,IA,ISEED)
            ELSE
              TAKE=.FALSE.
            ENDIF
            IF(TAKE) THEN
              DMIN=D0(IA)
              ISEED=IA
            ENDIF
          ENDIF
        ENDDO
        NG=NG+1
        ASSIGNED(ISEED)=NG
        NMEM=NMEM+1
        GMEM(NMEM)=ISEED
        NLEFT=NLEFT-1
        DO IA=1,NAT
          SCORE(IA)=0.D0
          IF(ASSIGNED(IA).EQ.0) THEN
            DX=AXYZ(1,IA)-AXYZ(1,ISEED)
            DY=AXYZ(2,IA)-AXYZ(2,ISEED)
            DZ=AXYZ(3,IA)-AXYZ(3,ISEED)
            SCORE(IA)=1.D0/DSQRT(DX*DX+DY*DY+DZ*DZ)
          ENDIF
        ENDDO
        DO WHILE((NMEM-GSTART(NG)+1.LT.G).AND.(NLEFT.GT.0))
          INEXT=0
          BEST=-1.D300
          DO IA=1,NAT
            IF(ASSIGNED(IA).EQ.0) THEN
              TOLS=1.D-9*MAX(ABS(SCORE(IA)),ABS(BEST))
              IF(INEXT.EQ.0) THEN
                TAKE=.TRUE.
              ELSEIF(LEGACY) THEN
                TAKE=SCORE(IA).GT.BEST
              ELSEIF(SCORE(IA).GT.BEST+TOLS) THEN
                TAKE=.TRUE.
              ELSEIF(ABS(SCORE(IA)-BEST).LE.TOLS) THEN
                TAKE=MS_KEYLT(KEY,IA,INEXT)
              ELSE
                TAKE=.FALSE.
              ENDIF
              IF(TAKE) THEN
                BEST=SCORE(IA)
                INEXT=IA
              ENDIF
            ENDIF
          ENDDO
          ASSIGNED(INEXT)=NG
          NMEM=NMEM+1
          GMEM(NMEM)=INEXT
          NLEFT=NLEFT-1
          DO IA=1,NAT
            IF(ASSIGNED(IA).EQ.0) THEN
              DX=AXYZ(1,IA)-AXYZ(1,INEXT)
              DY=AXYZ(2,IA)-AXYZ(2,INEXT)
              DZ=AXYZ(3,IA)-AXYZ(3,INEXT)
              SCORE(IA)=SCORE(IA)+1.D0/DSQRT(DX*DX+DY*DY+DZ*DZ)
            ENDIF
          ENDDO
        ENDDO
        GSTART(NG+1)=NMEM+1
C       members sorted by atom index (insertion sort)
        DO IA=GSTART(NG)+1,GSTART(NG+1)-1
          ITMP=GMEM(IA)
          JJ=IA-1
          DO WHILE(JJ.GE.GSTART(NG))
            IF(GMEM(JJ).LE.ITMP) EXIT
            GMEM(JJ+1)=GMEM(JJ)
            JJ=JJ-1
          ENDDO
          GMEM(JJ+1)=ITMP
        ENDDO
      ENDDO
      DEALLOCATE(KEY,ASSIGNED,D0,SCORE)
      RETURN
      END
C
C=======================================================================
C
      LOGICAL FUNCTION MS_KEYLT(KEY,IA,IB)
C
C   True when atom IA precedes atom IB in the lexicographic order of
C   the rounded emitter-relative coordinates (x, then y, then z).
C
      INTEGER KEY(3,*),IA,IB,K
      MS_KEYLT=.FALSE.
      DO K=1,3
        IF(KEY(K,IA).NE.KEY(K,IB)) THEN
          MS_KEYLT=KEY(K,IA).LT.KEY(K,IB)
          RETURN
        ENDIF
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE MS_SWEEP_EXTEND(NAT,AXYZ,NOV,NG,GMEM,GSTART,EMEM,
     1                           ESTART)
C
C   Overlapping domains for the sweep.  Every domain of MS_SWEEP_GROUPS
C   also takes the NOV atoms outside it with the largest sum of 1/r to
C   its own members (ties: MS_KEYLT, as in MS_SWEEP_GROUPS).  EMEM must
C   hold SUM over domains of MIN(NAT,size+NOV) entries.  Members are
C   sorted by atom index inside a domain.
C
      INTEGER NAT,NOV,NG,GMEM(*),GSTART(NG+1),EMEM(*),ESTART(NG+1)
      REAL*8 AXYZ(3,NAT)
C
      INTEGER, ALLOCATABLE :: KEY(:,:),IN(:)
      REAL*8, ALLOCATABLE :: SCORE(:)
      INTEGER IG,IA,IM,JA,K,INEXT,NPOS,NADD
      LOGICAL TAKE,MS_KEYLT
      REAL*8 DX,DY,DZ,BEST,TOLS
C
      ALLOCATE(KEY(3,NAT),IN(NAT),SCORE(NAT))
      DO IA=1,NAT
        KEY(1,IA)=NINT(1.D4*(AXYZ(1,IA)-AXYZ(1,1)))
        KEY(2,IA)=NINT(1.D4*(AXYZ(2,IA)-AXYZ(2,1)))
        KEY(3,IA)=NINT(1.D4*(AXYZ(3,IA)-AXYZ(3,1)))
      ENDDO
      NPOS=0
      ESTART(1)=1
      DO IG=1,NG
        IN=0
        DO IM=GSTART(IG),GSTART(IG+1)-1
          IN(GMEM(IM))=1
        ENDDO
        SCORE=0.D0
        DO IA=1,NAT
          IF(IN(IA).EQ.0) THEN
            DO IM=GSTART(IG),GSTART(IG+1)-1
              JA=GMEM(IM)
              DX=AXYZ(1,IA)-AXYZ(1,JA)
              DY=AXYZ(2,IA)-AXYZ(2,JA)
              DZ=AXYZ(3,IA)-AXYZ(3,JA)
              SCORE(IA)=SCORE(IA)+1.D0/DSQRT(DX*DX+DY*DY+DZ*DZ)
            ENDDO
          ENDIF
        ENDDO
        NADD=MIN(NOV,NAT-(GSTART(IG+1)-GSTART(IG)))
        DO K=1,NADD
          INEXT=0
          BEST=-1.D300
          DO IA=1,NAT
            IF(IN(IA).EQ.0) THEN
              TOLS=1.D-9*MAX(ABS(SCORE(IA)),ABS(BEST))
              IF(INEXT.EQ.0) THEN
                TAKE=.TRUE.
              ELSEIF(SCORE(IA).GT.BEST+TOLS) THEN
                TAKE=.TRUE.
              ELSEIF(ABS(SCORE(IA)-BEST).LE.TOLS) THEN
                TAKE=MS_KEYLT(KEY,IA,INEXT)
              ELSE
                TAKE=.FALSE.
              ENDIF
              IF(TAKE) THEN
                BEST=SCORE(IA)
                INEXT=IA
              ENDIF
            ENDIF
          ENDDO
          IN(INEXT)=1
        ENDDO
        DO IA=1,NAT
          IF(IN(IA).EQ.1) THEN
            NPOS=NPOS+1
            EMEM(NPOS)=IA
          ENDIF
        ENDDO
        ESTART(IG+1)=NPOS+1
      ENDDO
      DEALLOCATE(KEY,IN,SCORE)
      RETURN
      END

