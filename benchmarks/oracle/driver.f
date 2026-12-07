      PROGRAM ORACLE
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      DOUBLE PRECISION P(0:3,5), ANS(0:3,0:1), ACC(0:1), SCALE
      INTEGER H, I, J, K, NPOINT, IDX, CODE, PROJECT_IMAG
      COMMON /ORACLE_PROJECT/ PROJECT_IMAG
      CALL SETPARA('../../Cards/param_card.dat')
      CALL ML5_0_FORCE_STABILITY_CHECK(.TRUE.)
      READ(*,*) NPOINT,PROJECT_IMAG
      DO IDX=1,NPOINT
        READ(*,*) SCALE
        DO J=1,5
          READ(*,*) (P(I,J),I=0,3)
        ENDDO
        MU_R=SCALE
        CALL UPDATE_AS_PARAM()
        CALL MP_UPDATE_AS_PARAM()
        WRITE(*,'(A,I4,5ES26.17E3)') 'PARAM ', IDX,
     $       MDL_MT,MDL_MH,MU_R,G,ABS(GC_37)
        DO K=0,16
          H=K
          IF(K.EQ.0) H=-1
          CALL ML5_0_SLOOPMATRIXHEL_THRES(P,H,ANS,1D-9,ACC,CODE)
          WRITE(*,'(A,2I4,4ES26.17E3)') 'RESULT ',IDX,H,
     $         ANS(0,0),ANS(3,0),ANS(2,0),ANS(1,0)
          WRITE(*,'(A,3I5,ES26.17E3)') 'CHECK ',IDX,H,CODE,ACC(0)
        ENDDO
      ENDDO
      END
