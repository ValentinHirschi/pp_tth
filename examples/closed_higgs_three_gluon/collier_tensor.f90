! Direct independent rank-three tensor coefficients on the +i0 sheet.
! Input per line: bridge ID, q^2, (q-p)^2. p^2=0. All scales are in top units.
program closed_higgs_triangle_tensor
  use collier
  implicit none
  integer :: b, status, d, n0, n1, n2
  real(8) :: t, s, delta(0:2), pi
  complex(8) :: p(3), masses(3), c(0:1,0:3,0:3), cuv(0:1,0:3,0:3)
  complex(8) :: data(0:1,0:3,0:3,0:2), row(0:2)
  pi=acos(-1d0)
  masses=(0d0,0d0)
  call Init_cll(3,3,'')
  call SetMode_cll(2)
  call SetMuUV2_cll(1d0)
  call SetMuIR2_cll(1d0)
  do
    read(*,*,iostat=status) b,t,s
    if(status<0) exit
    if(status/=0) stop 1
    p=cmplx([0d0,s,t],0d0,kind=8)
    do d=0,2
      delta=0d0
      delta(2)=pi*pi/6d0
      if(d/=0) delta(d)=delta(d)+1d0
      call SetDeltaUV_cll(delta(1))
      call SetDeltaIR_cll(delta(1),delta(2))
      call InitEvent_cll()
      call C_cll(c,cuv,p,masses,3)
      data(:,:,:,d)=c
    enddo
    do n0=0,1
      do n1=0,3-2*n0
        do n2=0,3-2*n0-n1
          row=data(n0,n1,n2,:)
          row(1:2)=row(1:2)-row(0)
          ! Multiply r_Gamma-normalized tensor coefficients by
          ! exp(gamma_E eps) r_Gamma = 1-zeta(2) eps^2/2 + O(eps^3).
          row(0)=row(0)-row(2)*pi*pi/12d0
          write(*,'(A,4(1X,I2),8(1X,ES25.16E3))') 'TENSOR',b,n0,n1,n2,t,s, &
            (real(row(d),8),aimag(row(d)),d=2,0,-1)
        enddo
      enddo
    enddo
  enddo
end program
