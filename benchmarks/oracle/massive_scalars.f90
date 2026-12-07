program massive_scalars
  use avh_olo_forCutTools, only: olo_a0, olo_b0, olo_c0
  implicit none
  real(8) :: s, u, h
  complex(8) :: a(0:2), b(0:2,3), c(0:2)
  integer :: n, j, status
  do
    read(*,*,iostat=status) n,s,u,h
    if (status/=0) exit
    call olo_a0(a,1d0,1d0)
    call olo_b0(b(:,1),s,1d0,1d0,1d0)
    call olo_b0(b(:,2),u,1d0,1d0,1d0)
    call olo_b0(b(:,3),h,1d0,1d0,1d0)
    call olo_c0(c,s,u,h,1d0,1d0,1d0,1d0)
    write(*,'(A,I3,9ES27.18E3)') 'SCALAR ',n,real(a(0),8), &
      (real(b(0,j),8),aimag(b(0,j)),j=1,3),real(c(0),8),aimag(c(0))
  enddo
end program
