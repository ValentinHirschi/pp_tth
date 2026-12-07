      PROGRAM TIMING
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INTEGER NP, NB, NR, SELECTOR, BATCH, REP, MODE, PATH, PT, J,K
      INTEGER HH, H, H0, H1, CODE, COUNTS(3,5,2), CLASS
      INTEGER(KIND=8) RATE, BEG, FIN, TICKS(5,2)
      DOUBLE PRECISION P(0:3,5,5), ANS(0:3,0:1), ACC(0:1), SINK
      DOUBLE PRECISION SCORE(5,2), MU
      COMMON /ORACLE_PROJECT/ SELECTOR
      READ(*,*) NP,NB,NR,SELECTOR
      IF(NP.NE.5) STOP 1
      DO PT=1,NP
        DO J=1,5
          READ(*,*) (P(K,J,PT),K=0,3)
        ENDDO
      ENDDO
      CALL SYSTEM_CLOCK(BEG,RATE)
      CALL SETPARA('../../Cards/param_card.dat')
      MU_R=1D0
      CALL UPDATE_AS_PARAM()
      CALL MP_UPDATE_AS_PARAM()
      CALL ML5_0_FORCE_STABILITY_CHECK(.TRUE.)
      CALL SYSTEM_CLOCK(FIN)
      WRITE(*,'(A,ES24.15)') 'SETUP ',DBLE(FIN-BEG)/RATE
      CALL SYSTEM_CLOCK(BEG)
      CALL ML5_0_SLOOPMATRIXHEL_THRES(P(0,1,1),-1,ANS,1D-9,ACC,CODE)
      CALL SYSTEM_CLOCK(FIN)
      WRITE(*,'(A,ES24.15,I6)') 'FIRST ',DBLE(FIN-BEG)/RATE,CODE
      SINK=0D0
C     A complete warm pass primes both entry points at all five momenta.
      DO BATCH=0,NB
        TICKS=0
        COUNTS=0
        SCORE=0D0
        DO REP=1,NR
          IF(BATCH.EQ.0.AND.REP.GT.1) EXIT
          DO MODE=1,2
            PATH=1+MOD(MODE+BATCH+REP,2)
            H0=1
            H1=16
            IF(PATH.EQ.1) THEN
              H0=-1
              H1=-1
            ENDIF
            DO PT=1,NP
              CALL SYSTEM_CLOCK(BEG)
              DO H=H0,H1
                CALL ML5_0_SLOOPMATRIXHEL_THRES(P(0,1,PT),H,ANS,
     $                                          1D-9,ACC,CODE)
                SINK=SINK+ANS(1,0)
                CLASS=CODE/100-1
                IF(CLASS.LT.1.OR.CLASS.GT.3) STOP 2
                COUNTS(CLASS,PT,PATH)=COUNTS(CLASS,PT,PATH)+1
                IF(CLASS.EQ.3) SCORE(PT,PATH)=MAX(SCORE(PT,PATH),
     $            MAXVAL(ABS(ANS(1:3,0)))/MAX(ABS(ANS(0,0)),1D-290))
              ENDDO
              CALL SYSTEM_CLOCK(FIN)
              TICKS(PT,PATH)=TICKS(PT,PATH)+FIN-BEG
            ENDDO
          ENDDO
        ENDDO
        IF(BATCH.GT.0) THEN
          DO PT=1,NP
            DO PATH=1,2
              WRITE(*,'(A,3I4,ES25.16,3I8,ES25.16)')
     $          'WARM ',BATCH,PT,PATH,DBLE(TICKS(PT,PATH))/(RATE*NR),
     $          (COUNTS(K,PT,PATH),K=1,3),SCORE(PT,PATH)
            ENDDO
          ENDDO
        ENDIF
      ENDDO
      WRITE(*,'(A,ES24.15)') 'CHECKSUM ',SINK
      END
