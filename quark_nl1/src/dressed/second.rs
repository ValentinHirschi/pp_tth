//! Second evaluation of the scalar integrals: direct Feynman parameters on complex contours. It shares no equation with
//! amf.rs: no recurrence, no added mass, no relation between different powers.
//!
//!   I_S(d,alpha) = Gamma(nu-d/2)/Gamma(alpha) int prod dx delta(1-x_ref) x_b^(alpha-1) U^(nu-d) (F-i0)^(d/2-nu),
//!   U = sum x, F = 1/2 sum Y_ij x_i x_j, nu = |S| + alpha, Y_bb = 0, so F = A + x_b L with A, L free of x_b.
//!
//! Contours. (a) Families with an undressed gluon g: every negative Y_ij contains g or b. Both variables get the phase
//! e^{i th}; the terms of F then have phases 0, th, th-pi, 2 th-pi, inside one half plane.
//! (b) Families of three massive lines M (on shell), N (off shell), X (on shell, beyond the cuts s and t):
//! F = Q(M,N) + X^2 - 2 X0 X + x_b L, X0 = ((t-2) M + (s-2) N)/2 > 0. With X = X0 z the X-part is X0^2 (z^2 - 2 z), and the path
//! z = exp(y - i th tanh y) passes the two real zeros of F on the sides that -i0 demands: Im(z^2-2z) < 0 on both sides of
//! z = 1, where F = Q - X0^2 < 0. x_b = |x_b| e^{i ph} gives Im(x_b L) < 0. So Im F <= 0 everywhere and F has no zero.
