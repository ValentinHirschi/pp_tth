! Independent OneLOop calls. All momenta and squared masses use mt^2=1.
program scalar_bank
#if REAL_KIND == 8
  use avh_olo_forCutTools_dp, only: olo_a0, olo_b0, olo_c0, olo_d0, olo_onshell
#else
  use avh_olo_forCutTools_qp, only: olo_a0, olo_b0, olo_c0, olo_d0, olo_onshell
#endif
  implicit none
  integer, parameter :: rk=REAL_KIND
  real(rk) :: q(6), m(4)
  complex(rk) :: result(0:2)
  integer :: i, id, n, status
  call olo_onshell(1d-25)
  do
    read(*,*,iostat=status) id,n,q,m
    if (status<0) exit
    if (status/=0) stop 1
    select case(n)
    case(1)
      call olo_a0(result,m(1),1.0_rk)
    case(2)
      call olo_b0(result,q(1),m(1),m(2),1.0_rk)
    case(3)
      call olo_c0(result,q(1),q(2),q(3),m(1),m(2),m(3),1.0_rk)
    case(4)
      call olo_d0(result,q(1),q(2),q(3),q(4),q(5),q(6),m(1),m(2),m(3),m(4),1.0_rk)
    case default
      stop 2
    end select
    write(*,'(A,1X,I8,6(1X,ES48.36E4))') 'SCALAR',id,(real(result(i),kind=rk),aimag(result(i)),i=2,0,-1)
  enddo
end program
