! Optional independent binary64 comparison, including direct rank-zero pentagons.
program scalar_bank_collier
  use collier
  implicit none
  integer :: i, id, n, status, k
  real(8) :: q(10), m(5), delta(0:2), eerr(0:0)
  complex(8) :: p(10), m2(5), entry(0:2), e(0:0,0:0,0:0,0:0,0:0), euv(0:0,0:0,0:0,0:0,0:0)
  call Init_cll(5,0,'')
  call SetMode_cll(2)
  call SetMuUV2_cll(1d0)
  call SetMuIR2_cll(1d0)
  do
    read(*,*,iostat=status) id,n,q,m
    if(status<0) exit
    if(status/=0) stop 1
    p=cmplx(q,0d0,kind=8)
    m2=cmplx(m,0d0,kind=8)
    do k=0,2
      delta=0d0
      ! COLLIER manual Eq. 12: translate its finite coefficients to the r_Gamma convention.
      delta(2)=acos(-1d0)**2/6d0
      if(k/=0) delta(k)=delta(k)+1d0
      call SetDeltaUV_cll(delta(1))
      call SetDeltaIR_cll(delta(1),delta(2))
      call InitEvent_cll()
      select case(n)
      case(1)
        call A0_cll(entry(k),m2(1))
      case(2)
        call B0_cll(entry(k),p(1),m2(1),m2(2))
      case(3)
        call C0_cll(entry(k),p(1:3),m2(1:3))
      case(4)
        call D0_cll(entry(k),p(1:6),m2(1:4))
      case(5)
        call E_cll(e,euv,p(1:10),m2,0,eerr)
        entry(k)=e(0,0,0,0,0)
      end select
    enddo
    entry(1:2)=entry(1:2)-entry(0)
    write(*,'(A,1X,I8,6(1X,ES28.18E3))') 'SCALAR',id,(real(entry(i),8),aimag(entry(i)),i=2,0,-1)
  enddo
end program
