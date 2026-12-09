! Minimal C-callable wrapper around COLLIER 1.2.9 (MG5_aMC_v3_7_0/HEPTools/collier, prebuilt libcollier.so, GCC 15.2)
! used ONLY as an independent cross-check of the class-D box tensor integrals (rank <= 3, N = 4).
module cwrap
  use iso_c_binding
  use collier
  implicit none
contains
  subroutine cw_init(mode) bind(C, name="cw_init")
    integer(c_int), value :: mode
    call Init_cll(4, 3, "")
    call SetMode_cll(int(mode))
  end subroutine
  subroutine cw_set(muuv2, muir2, duv, dir1, dir2) bind(C, name="cw_set")
    real(c_double), value :: muuv2, muir2, duv, dir1, dir2
    call SetMuUV2_cll(muuv2)
    call SetMuIR2_cll(muir2)
    call SetDeltaUV_cll(duv)
    call SetDeltaIR_cll(dir1, dir2)
  end subroutine
  ! D coefficients D(n0,n1,n2,n3), n0 = 0..1, n_i = 0..3 ; out arrays (2,4,4,4) column-major
  subroutine cw_d(minv_re, minv_im, m2_re, m2_im, dre, dim, err) bind(C, name="cw_d")
    real(c_double), intent(in) :: minv_re(6), minv_im(6), m2_re(4), m2_im(4)
    real(c_double), intent(out) :: dre(0:1,0:3,0:3,0:3), dim(0:1,0:3,0:3,0:3), err(0:3)
    double complex :: MomInv(6), masses2(0:3), Dc(0:1,0:3,0:3,0:3), Duv(0:1,0:3,0:3,0:3)
    double precision :: Derr(0:3)
    integer :: i
    do i = 1, 6
      MomInv(i) = dcmplx(minv_re(i), minv_im(i))
    end do
    do i = 0, 3
      masses2(i) = dcmplx(m2_re(i+1), m2_im(i+1))
    end do
    call D_cll(Dc, Duv, MomInv, masses2, 3, Derr)
    dre = dble(Dc)
    dim = aimag(Dc)
    err = Derr
  end subroutine
end module cwrap
