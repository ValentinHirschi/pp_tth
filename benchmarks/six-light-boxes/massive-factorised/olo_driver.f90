! Reads lines "C p1 p2 p3 m1 m2 m3" or "D p1 p2 p3 p4 p12 p23 m1 m2 m3 m4" or "B p m1 m2" (squared masses,
! real, quad precision) and prints OneLOop's rslt(0:2) (coefficients of eps^0, eps^-1, eps^-2) in quad precision.
program olo_driver
  use avh_olo_qp
  implicit none
  integer, parameter :: q = kind(1.0q0)
  character(len=1) :: t
  real(q) :: p(6), m(4)
  complex(q) :: r(0:2), mc(4)
  integer :: ios
  character(len=2000) :: line
  call olo_scale(1.0d0)
  call olo_onshell(1.0d-30)
  do
    read(*, '(A)', iostat=ios) line
    if (ios /= 0) exit
    t = line(1:1)
    if (t == 'C') then
      read(line(2:), *) p(1:3), m(1:3)
      mc(1:3) = cmplx(m(1:3), 0.0_q, kind=q)
      call olo_c0(r, p(1), p(2), p(3), mc(1), mc(2), mc(3))
    else if (t == 'D') then
      read(line(2:), *) p(1:6), m(1:4)
      mc = cmplx(m, 0.0_q, kind=q)
      call olo_d0(r, p(1), p(2), p(3), p(4), p(5), p(6), mc(1), mc(2), mc(3), mc(4))
    else if (t == 'B') then
      read(line(2:), *) p(1), m(1:2)
      mc(1:2) = cmplx(m(1:2), 0.0_q, kind=q)
      call olo_b0(r, p(1), mc(1), mc(2))
    else
      exit
    end if
    write(*, '(A,6ES45.34E3)') 'R ', real(r(0)), aimag(r(0)), real(r(1)), aimag(r(1)), real(r(2)), aimag(r(2))
  end do
end program
