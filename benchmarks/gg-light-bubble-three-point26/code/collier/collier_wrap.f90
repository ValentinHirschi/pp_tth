module collier_c_wrap
  use iso_c_binding
  use COLLIER
  implicit none
contains
  subroutine cll_init(nmax, rmax) bind(C, name="cll_init")
    integer(c_int), value :: nmax, rmax
    call Init_cll(nmax, rmax, "", .true.)
    call SetMode_cll(1)
  end subroutine

  subroutine cll_set_scales(mu_uv2, mu_ir2, del_uv, del_ir1, del_ir2) bind(C, name="cll_set_scales")
    real(c_double), value :: mu_uv2, mu_ir2, del_uv, del_ir1, del_ir2
    call SetMuUV2_cll(mu_uv2)
    call SetMuIR2_cll(mu_ir2)
    call SetDeltaUV_cll(del_uv)
    call SetDeltaIR_cll(del_ir1, del_ir2)
  end subroutine

  ! Evaluate TNten_cll for N in {2,3,4} and rank <= 3.
  ! MomVec: (0:3, N-1) in Fortran = (N-1, 4) in C (double complex)
  ! MomInv: (N*(N-1)/2) double complex
  ! masses2: (0:N-1) double complex
  ! Output Tten, Ttenuv: length GetNt_cll(rank) = 1 (r=0), 5 (r=1), 15 (r=2), 35 (r=3)
  ! Note COLLIER tensor indexing for TNten(n0,n1,n2,n3) flattened: let's return explicit 4D array (0:3,0:3,0:3,0:3)
  ! indexed by (n0, n1, n2, n3) with n0+n1+n2+n3 <= rank! That has 4^4 = 256 entries, zero flattening ambiguity!
  subroutine cll_eval_tn(N, rank, MomVec, MomInv, masses2, T0, T1, T2, T3, T0uv, T1uv, T2uv, T3uv) bind(C, name="cll_eval_tn")
    integer(c_int), value :: N, rank
    complex(c_double_complex), intent(in) :: MomVec(0:3, N-1)
    complex(c_double_complex), intent(in) :: MomInv(N*(N-1)/2)
    complex(c_double_complex), intent(in) :: masses2(0:N-1)
    complex(c_double_complex), intent(out) :: T0, T1(0:3), T2(0:3,0:3), T3(0:3,0:3,0:3)
    complex(c_double_complex), intent(out) :: T0uv, T1uv(0:3), T2uv(0:3,0:3), T3uv(0:3,0:3,0:3)
    complex(c_double_complex), allocatable :: Tten(:,:,:,:), Ttenuv(:,:,:,:)
    integer :: a, b, c, n0, n1, n2, n3, cnt(0:3)

    allocate(Tten(0:rank, 0:rank, 0:rank, 0:rank))
    allocate(Ttenuv(0:rank, 0:rank, 0:rank, 0:rank))
    Tten = (0d0, 0d0)
    Ttenuv = (0d0, 0d0)
    call TNten_cll(Tten, Ttenuv, MomVec, MomInv, masses2, N, rank)

    T0 = Tten(0, 0, 0, 0)
    T0uv = Ttenuv(0, 0, 0, 0)
    T1 = (0d0, 0d0); T1uv = (0d0, 0d0)
    T2 = (0d0, 0d0); T2uv = (0d0, 0d0)
    T3 = (0d0, 0d0); T3uv = (0d0, 0d0)

    if (rank >= 1) then
      do a = 0, 3
        cnt = 0; cnt(a) = cnt(a) + 1
        T1(a) = Tten(cnt(0), cnt(1), cnt(2), cnt(3))
        T1uv(a) = Ttenuv(cnt(0), cnt(1), cnt(2), cnt(3))
      end do
    end if
    if (rank >= 2) then
      do a = 0, 3
        do b = 0, 3
          cnt = 0; cnt(a) = cnt(a) + 1; cnt(b) = cnt(b) + 1
          T2(a, b) = Tten(cnt(0), cnt(1), cnt(2), cnt(3))
          T2uv(a, b) = Ttenuv(cnt(0), cnt(1), cnt(2), cnt(3))
        end do
      end do
    end if
    if (rank >= 3) then
      do a = 0, 3
        do b = 0, 3
          do c = 0, 3
            cnt = 0; cnt(a) = cnt(a) + 1; cnt(b) = cnt(b) + 1; cnt(c) = cnt(c) + 1
            T3(a, b, c) = Tten(cnt(0), cnt(1), cnt(2), cnt(3))
            T3uv(a, b, c) = Ttenuv(cnt(0), cnt(1), cnt(2), cnt(3))
          end do
        end do
      end do
    end if
    deallocate(Tten, Ttenuv)
  end subroutine
end module
