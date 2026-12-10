module cll_coefs_wrap
  use iso_c_binding
  use COLLIER
  implicit none
contains
  subroutine cc_init(nmax, rmax) bind(C, name="cc_init")
    integer(c_int), value :: nmax, rmax
    call Init_cll(nmax, rmax, "", .true.)
    call SetMode_cll(1)
  end subroutine

  subroutine cc_scales(mu_uv2, mu_ir2, del_uv, del_ir1, del_ir2) bind(C, name="cc_scales")
    real(c_double), value :: mu_uv2, mu_ir2, del_uv, del_ir1, del_ir2
    call SetMuUV2_cll(mu_uv2)
    call SetMuIR2_cll(mu_ir2)
    call SetDeltaUV_cll(del_uv)
    call SetDeltaIR_cll(del_ir1, del_ir2)
  end subroutine

  ! three-point coefficients C(n0,n1,n2), n0 <= rmax/2, flattened Fortran order (0:rmax/2,0:rmax,0:rmax)
  subroutine cc_c(rmax, MomInv, mass2, C, Cuv) bind(C, name="cc_c")
    integer(c_int), value :: rmax
    complex(c_double_complex), intent(in) :: MomInv(3), mass2(0:2)
    complex(c_double_complex), intent(out) :: C(0:rmax/2, 0:rmax, 0:rmax), Cuv(0:rmax/2, 0:rmax, 0:rmax)
    C = (0d0, 0d0); Cuv = (0d0, 0d0)
    call C_cll(C, Cuv, MomInv, mass2, rmax)
  end subroutine

  ! four-point coefficients D(n0,n1,n2,n3)
  subroutine cc_d(rmax, MomInv, mass2, D, Duv) bind(C, name="cc_d")
    integer(c_int), value :: rmax
    complex(c_double_complex), intent(in) :: MomInv(6), mass2(0:3)
    complex(c_double_complex), intent(out) :: D(0:rmax/2, 0:rmax, 0:rmax, 0:rmax), Duv(0:rmax/2, 0:rmax, 0:rmax, 0:rmax)
    D = (0d0, 0d0); Duv = (0d0, 0d0)
    call D_cll(D, Duv, MomInv, mass2, rmax)
  end subroutine
end module
