      PROGRAM COLOURORACLE
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      DOUBLE PRECISION P(0:3,5), ANS(0:3,0:1), ACC(0:1), SCALE
      INTEGER H,I,J,K,M,CODE
      COMPLEX*16 JB(2,2),JL(3,3,2),B(3),L(3,3),Z(4)
      COMMON /ML5_0_JAMPB/ JB
      COMMON /ML5_0_JAMPL/ JL
      CALL SETPARA('../../Cards/param_card.dat')
      CALL ML5_0_FORCE_STABILITY_CHECK(.TRUE.)
      READ(*,*) SCALE
      DO J=1,5
        READ(*,*) (P(I,J),I=0,3)
      ENDDO
      MU_R=SCALE
      CALL UPDATE_AS_PARAM()
      CALL MP_UPDATE_AS_PARAM()
      DO H=1,16
        CALL ML5_0_SLOOPMATRIXHEL_THRES(P,H,ANS,1D-9,ACC,CODE)
        WRITE(*,'(A,2I4,5ES26.17E3)') 'ORACLERES ',H,CODE,ACC(0),
     $     ANS(0,0),ANS(3,0),ANS(2,0),ANS(1,0)
        B=0D0
        L=0D0
        DO M=1,2
          B(1:2)=B(1:2)+JB(:,M)
          L(:,:)=L(:,:)+JL(:,:,M)
        ENDDO
C       The third MG tensor is delta_ij Tr(T^a T^b).
C       Our basis instead has delta_ij delta^ab, so L3 changes by 1/2.
        L(:,3)=L(:,3)*0.5D0
        DO I=1,2
          DO J=1,3
            Z(1)=2D0*DCONJG(B(I))*B(J)
            DO K=1,3
              Z(5-K)=2D0*DCONJG(B(I))*L(K,J)
            ENDDO
            WRITE(*,'(A,3I4,8ES26.17E3)') 'ORACLECOL ',H,I,J,
     $       (DBLE(Z(K)),DIMAG(Z(K)),K=1,4)
          ENDDO
        ENDDO
      ENDDO
      END
