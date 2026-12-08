! Four-dimensional Cartesian tensor integrals and D-dimensional metric
! coefficients through the finite time-like value, with separated IR/UV poles.
! The latter are unique for N<=4. Five-point metric terms are computed from
! convergent parameter integrals separately. Input is in squared-top-mass units.
program direct_evanescent_tensors
  use collier
  implicit none
  integer :: id,n,r,ios,mode
  real(8) :: m(5),qs(0:3,4),s(10)
  character(256) :: folder,selected_mode
  call get_command_argument(1,folder)
  call get_command_argument(2,selected_mode)
  mode=2
  if(len_trim(selected_mode)>0) read(selected_mode,*) mode
  call Init_cll(5,5,trim(folder))
  call SetMode_cll(mode)
  call SwitchOffErrStop_cll()
  call SetMuUV2_cll(1d0)
  call SetMuIR2_cll(1d0)
  do
    read(*,*,iostat=ios) id,n,r,m,qs,s
    if(ios<0) exit
    if(ios/=0 .or. n<1 .or. n>5 .or. r<0 .or. r>5) stop 1
    call measure(id,n,r,cmplx(m,0d0,8),cmplx(qs,0d0,8),cmplx(s,0d0,8))
  enddo
contains
  subroutine measure(id,n,r,m,q,s)
    integer,intent(in) :: id,n,r
    complex(8),intent(in) :: m(5),q(0:3,4),s(10)
    integer :: k,a,b,c,d,flag
    real(8) :: delta(0:2),pi
    complex(8) :: avec(0:r/2),auv(0:r/2)
    complex(8) :: bvec(0:r/2,0:r),buv(0:r/2,0:r)
    complex(8) :: cvec(0:r/2,0:r,0:r),cuv(0:r/2,0:r,0:r)
    complex(8) :: dvec(0:r/2,0:r,0:r,0:r),duv(0:r/2,0:r,0:r,0:r)
    complex(8) :: tens(0:r,0:r,0:r,0:r),tuv(0:r,0:r,0:r,0:r)
    complex(8) :: data(0:r,0:r,0:r,0:r,0:2), metric(0:r/2,0:r,0:r,0:r,0:2)
    pi=acos(-1d0)
    metric=(0d0,0d0)
    do k=0,2
      delta=0d0
      delta(2)=pi*pi/6d0
      if(k/=0) delta(k)=delta(k)+1d0
      call SetDeltaUV_cll(delta(1))
      call SetDeltaIR_cll(delta(1),delta(2))
      call InitEvent_cll()
      if(n==1) then
        call Aten_cll(tens,tuv,m(1:1),r)
      else
        call TNten_cll(tens,tuv,q(:,:n-1),s(:n*(n-1)/2),m(:n),n,r)
      endif
      data(:,:,:,:,k)=tens
      select case(n)
      case(1)
        call A_cll(avec,auv,m(1),r)
        metric(:,0,0,0,k)=avec
      case(2)
        call B_cll(bvec,buv,s(1),m(1),m(2),r)
        metric(:,:,0,0,k)=bvec
      case(3)
        call C_cll(cvec,cuv,s(:3),m(:3),r)
        metric(:,:,:,0,k)=cvec
      case(4)
        call D_cll(dvec,duv,s(:6),m(:4),r)
        metric(:,:,:,:,k)=dvec
      end select
      call GetErrFlag_cll(flag)
      if(flag<=-10) then
        write(*,'(A,2(1X,I6))') 'INVALID',id,flag
        return
      endif
    enddo
    do a=0,r
      do b=0,r-a
        do c=0,r-a-b
          do d=0,r-a-b-c
            call emit('C',id,a,b,c,d,data(a,b,c,d,:))
          enddo
        enddo
      enddo
    enddo
    if(n==5) return
    do a=1,r/2
      do b=0,merge(r-2*a,0,n>=2)
        do c=0,merge(r-2*a-b,0,n>=3)
          do d=0,merge(r-2*a-b-c,0,n>=4)
            call emit('M',id,a,b,c,d,metric(a,b,c,d,:))
          enddo
        enddo
      enddo
    enddo
  end subroutine
  subroutine emit(kind,id,a,b,c,d,raw)
    character,intent(in) :: kind
    integer,intent(in) :: id,a,b,c,d
    complex(8),intent(in) :: raw(0:2)
    complex(8) :: v(0:2)
    integer:: k
    v(1:2)=raw(1:2)-raw(0)
    ! The coefficients are those of exp(gamma_E epsilon) T_raw. The
    ! initially selected r_Gamma measure differs by -zeta(2)epsilon^2/2.
    v(0)=raw(0)-v(2)*acos(-1d0)**2/12d0
    write(*,'(A,1X,I6,4(1X,I2),6(1X,ES25.16E3))') kind,id,a,b,c,d,(real(v(k),8),aimag(v(k)),k=2,0,-1)
  end subroutine
end program
