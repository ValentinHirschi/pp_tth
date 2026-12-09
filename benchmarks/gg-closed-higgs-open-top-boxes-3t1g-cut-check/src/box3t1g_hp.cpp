// Independent high-precision 3t1g Class-D open-top box engine.
// Templated over Real = double (53b), long double (64b), __float128 (113b).
// Zero dependence on OneLOop, COLLIER, Passarino-Veltman, or producer code.
// Compile: g++ -O3 -std=c++17 box3t1g_hp.cpp -lquadmath -o box3t1g_hp

#include <quadmath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <array>
#include <iostream>
#include <sstream>
#include <chrono>
#include <algorithm>
#include <stdexcept>

// ==================== Precision Traits ====================
template <typename R> struct Traits;

template <> struct Traits<double> {
    static const char* name() { return "float64"; }
    static int bits() { return 53; }
    static double zero() { return 0.0; }
    static double one() { return 1.0; }
    static double half() { return 0.5; }
    static double pi() { return 3.141592653589793238462643383279502884; }
    static double gamma_e() { return 0.577215664901532860606512090082402431; }
    static double eps_tol() { return 1e-15; }
    static double s_max() { return 42.0; }
    static int taylor_terms() { return 18; }
    static double parse(const char* s) { return std::strtod(s, nullptr); }
    static double rabs(double x) { return std::fabs(x); }
    static double rsqrt(double x) { return std::sqrt(x); }
    static double rlog(double x) { return std::log(x); }
    static double rexp(double x) { return std::exp(x); }
    static double rcos(double x) { return std::cos(x); }
    static double rsin(double x) { return std::sin(x); }
    static double ratan(double x) { return std::atan(x); }
    static double ratan2(double y, double x) { return std::atan2(y, x); }
    static double rsinh(double x) { return std::sinh(x); }
    static double rcosh(double x) { return std::cosh(x); }
    static double rasinh(double x) { return std::asinh(x); }
    static std::string fmt(double x) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.17e", x);
        return std::string(buf);
    }
};

template <> struct Traits<long double> {
    static const char* name() { return "float80"; }
    static int bits() { return 64; }
    static long double zero() { return 0.0L; }
    static long double one() { return 1.0L; }
    static long double half() { return 0.5L; }
    static long double pi() { return 3.1415926535897932384626433832795028841971L; }
    static long double gamma_e() { return 0.5772156649015328606065120900824024310422L; }
    static long double eps_tol() { return 1e-18L; }
    static long double s_max() { return 52.0L; }
    static int taylor_terms() { return 22; }
    static long double parse(const char* s) { return std::strtold(s, nullptr); }
    static long double rabs(long double x) { return std::fabsl(x); }
    static long double rsqrt(long double x) { return std::sqrtl(x); }
    static long double rlog(long double x) { return std::logl(x); }
    static long double rexp(long double x) { return std::expl(x); }
    static long double rcos(long double x) { return std::cosl(x); }
    static long double rsin(long double x) { return std::sinl(x); }
    static long double ratan(long double x) { return std::atanl(x); }
    static long double ratan2(long double y, long double x) { return std::atan2l(y, x); }
    static long double rsinh(long double x) { return std::sinhl(x); }
    static long double rcosh(long double x) { return std::coshl(x); }
    static long double rasinh(long double x) { return std::asinhl(x); }
    static std::string fmt(long double x) {
        char buf[80];
        std::snprintf(buf, sizeof(buf), "%.21Le", x);
        return std::string(buf);
    }
};

template <> struct Traits<__float128> {
    static const char* name() { return "float128"; }
    static int bits() { return 113; }
    static __float128 zero() { return 0.0Q; }
    static __float128 one() { return 1.0Q; }
    static __float128 half() { return 0.5Q; }
    static __float128 pi() { return 3.14159265358979323846264338327950288419716939937510Q; }
    static __float128 gamma_e() { return 0.57721566490153286060651209008240243104215933593992Q; }
    static __float128 eps_tol() { return 1e-32Q; }
    static __float128 s_max() { return 95.0Q; }
    static int taylor_terms() { return 36; }
    static __float128 parse(const char* s) { return strtoflt128(s, nullptr); }
    static __float128 rabs(__float128 x) { return fabsq(x); }
    static __float128 rsqrt(__float128 x) { return sqrtq(x); }
    static __float128 rlog(__float128 x) { return logq(x); }
    static __float128 rexp(__float128 x) { return expq(x); }
    static __float128 rcos(__float128 x) { return cosq(x); }
    static __float128 rsin(__float128 x) { return sinq(x); }
    static __float128 ratan(__float128 x) { return atanq(x); }
    static __float128 ratan2(__float128 y, __float128 x) { return atan2q(y, x); }
    static __float128 rsinh(__float128 x) { return sinhq(x); }
    static __float128 rcosh(__float128 x) { return coshq(x); }
    static __float128 rasinh(__float128 x) { return asinhq(x); }
    static std::string fmt(__float128 x) {
        char buf[128];
        quadmath_snprintf(buf, sizeof(buf), "%.35Qe", x);
        return std::string(buf);
    }
};

// ==================== Complex<R> ====================
template <typename R>
struct Cpx {
    R re, im;
    Cpx() : re(R(0)), im(R(0)) {}
    Cpx(R r) : re(r), im(R(0)) {}
    Cpx(R r, R i) : re(r), im(i) {}
    Cpx operator+(const Cpx& o) const { return {re + o.re, im + o.im}; }
    Cpx operator-(const Cpx& o) const { return {re - o.re, im - o.im}; }
    Cpx operator-() const { return {-re, -im}; }
    Cpx operator*(const Cpx& o) const { return {re * o.re - im * o.im, re * o.im + im * o.re}; }
    Cpx operator*(R s) const { return {re * s, im * s}; }
    Cpx operator/(R s) const { return {re / s, im / s}; }
    Cpx operator/(const Cpx& o) const {
        // Smith's stable complex division
        if (Traits<R>::rabs(o.re) >= Traits<R>::rabs(o.im)) {
            R r = o.im / o.re;
            R d = o.re + o.im * r;
            return {(re + im * r) / d, (im - re * r) / d};
        } else {
            R r = o.re / o.im;
            R d = o.im + o.re * r;
            return {(re * r + im) / d, (im * r - re) / d};
        }
    }
    Cpx& operator+=(const Cpx& o) { re += o.re; im += o.im; return *this; }
    Cpx& operator-=(const Cpx& o) { re -= o.re; im -= o.im; return *this; }
};

template <typename R>
inline Cpx<R> operator*(R s, const Cpx<R>& z) { return {s * z.re, s * z.im}; }

template <typename R>
inline Cpx<R> cconj(const Cpx<R>& z) { return {z.re, -z.im}; }

template <typename R>
inline R cabs(const Cpx<R>& z) {
    R a = Traits<R>::rabs(z.re), b = Traits<R>::rabs(z.im);
    if (a == R(0)) return b;
    if (b == R(0)) return a;
    if (a >= b) { R r = b / a; return a * Traits<R>::rsqrt(R(1) + r * r); }
    else { R r = a / b; return b * Traits<R>::rsqrt(R(1) + r * r); }
}

template <typename R>
inline Cpx<R> clog_i0(const Cpx<R>& z, int i0_sign) {
    // Principal log with explicit +/- i0 on the negative real axis (i0_sign = -1 for -i0, +1 for +i0)
    R r = cabs(z);
    R ang;
    if (z.im == R(0) && z.re < R(0)) {
        ang = R(i0_sign) * Traits<R>::pi();
    } else {
        ang = Traits<R>::ratan2(z.im, z.re);
    }
    return {Traits<R>::rlog(r), ang};
}

// ==================== Gauss-Legendre on [0, 1] ====================
template <typename R>
void gl01(int n, std::vector<R>& xs, std::vector<R>& ws) {
    xs.resize(n);
    ws.resize(n);
    const R pi = Traits<R>::pi();
    const R tol = Traits<R>::eps_tol();
    int m = (n + 1) / 2;
    for (int k = 1; k <= m; ++k) {
        R u = Traits<R>::rcos(pi * (R(k) - R(0.25)) / (R(n) + R(0.5)));
        R dP = R(1);
        for (int it = 0; it < 25; ++it) {
            R P0 = R(1), P1 = u;
            for (int j = 2; j <= n; ++j) {
                R P2 = (R(2 * j - 1) * u * P1 - R(j - 1) * P0) / R(j);
                P0 = P1; P1 = P2;
            }
            dP = R(n) * (u * P1 - P0) / (u * u - R(1));
            R du = P1 / dP;
            u -= du;
            if (Traits<R>::rabs(du) <= tol) break;
        }
        R w = R(2) / ((R(1) - u * u) * dP * dP);
        // Note: k=1 gives u near +1, so x = (1 - u)/2 is near 0!
        xs[k - 1] = (R(1) - u) * R(0.5);
        xs[n - k] = (R(1) + u) * R(0.5);
        ws[k - 1] = w * R(0.5);
        ws[n - k] = w * R(0.5);
    }
}

// ==================== 4-vectors and 4x4 Dirac Algebra ====================
template <typename R>
using Vec4 = std::array<R, 4>;

template <typename R>
inline R mdot(const Vec4<R>& a, const Vec4<R>& b) {
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}
template <typename R>
inline Vec4<R> vadd(const Vec4<R>& a, const Vec4<R>& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]};
}
template <typename R>
inline Vec4<R> vsub(const Vec4<R>& a, const Vec4<R>& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]};
}
template <typename R>
inline Vec4<R> vneg(const Vec4<R>& a) { return {-a[0], -a[1], -a[2], -a[3]}; }

template <typename R>
struct Mat4 {
    Cpx<R> m[4][4];
    Mat4() {
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) m[i][j] = Cpx<R>();
    }
    static Mat4 eye() {
        Mat4 A;
        for (int i = 0; i < 4; ++i) A.m[i][i] = Cpx<R>(R(1), R(0));
        return A;
    }
};

template <typename R>
inline Mat4<R> madd(const Mat4<R>& A, const Mat4<R>& B) {
    Mat4<R> C;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) C.m[i][j] = A.m[i][j] + B.m[i][j];
    return C;
}
template <typename R>
inline Mat4<R> msub(const Mat4<R>& A, const Mat4<R>& B) {
    Mat4<R> C;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) C.m[i][j] = A.m[i][j] - B.m[i][j];
    return C;
}
template <typename R>
inline Mat4<R> mscale(const Mat4<R>& A, const Cpx<R>& s) {
    Mat4<R> C;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) C.m[i][j] = A.m[i][j] * s;
    return C;
}
template <typename R>
inline Mat4<R> mmul(const Mat4<R>& A, const Mat4<R>& B) {
    Mat4<R> C;
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 4; ++k) {
            Cpx<R> aik = A.m[i][k];
            if (aik.re == R(0) && aik.im == R(0)) continue;
            for (int j = 0; j < 4; ++j) C.m[i][j] += aik * B.m[k][j];
        }
    return C;
}
template <typename R>
inline Cpx<R> mtr(const Mat4<R>& A) {
    return A.m[0][0] + A.m[1][1] + A.m[2][2] + A.m[3][3];
}
template <typename R>
inline Cpx<R> mtr_mul(const Mat4<R>& A, const Mat4<R>& B) {
    Cpx<R> s;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) s += A.m[i][j] * B.m[j][i];
    return s;
}
template <typename R>
inline Mat4<R> mdag(const Mat4<R>& A) {
    Mat4<R> C;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) C.m[i][j] = cconj(A.m[j][i]);
    return C;
}

template <typename R>
struct DiracBasis {
    Mat4<R> g_up[4];
    Mat4<R> g_lo[4];
    R metric[4];
    DiracBasis() {
        metric[0] = R(1); metric[1] = R(-1); metric[2] = R(-1); metric[3] = R(-1);
        // Weyl representation
        Cpx<R> I1(R(1), R(0)), M1(R(-1), R(0)), Ii(R(0), R(1)), Mi(R(0), R(-1));
        // gamma^0 = [[0, I2], [I2, 0]]
        g_up[0].m[0][2] = I1; g_up[0].m[1][3] = I1; g_up[0].m[2][0] = I1; g_up[0].m[3][1] = I1;
        // gamma^1 = [[0, s1], [-s1, 0]]
        g_up[1].m[0][3] = I1; g_up[1].m[1][2] = I1; g_up[1].m[2][1] = M1; g_up[1].m[3][0] = M1;
        // gamma^2 = [[0, s2], [-s2, 0]], s2 = [[0, -i], [i, 0]]
        g_up[2].m[0][3] = Mi; g_up[2].m[1][2] = Ii; g_up[2].m[2][1] = Ii; g_up[2].m[3][0] = Mi;
        // gamma^3 = [[0, s3], [-s3, 0]], s3 = [[1, 0], [0, -1]]
        g_up[3].m[0][2] = I1; g_up[3].m[1][3] = M1; g_up[3].m[2][0] = M1; g_up[3].m[3][1] = I1;
        for (int mu = 0; mu < 4; ++mu)
            g_lo[mu] = mscale(g_up[mu], Cpx<R>(metric[mu], R(0)));
    }
    Mat4<R> slash(const Vec4<R>& p) const {
        Mat4<R> S;
        for (int mu = 0; mu < 4; ++mu) {
            R c = p[mu];
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    S.m[i][j] += g_lo[mu].m[i][j] * c;
        }
        return S;
    }
};

// ==================== Closed-Top Triangle F0, F1 (Both Furry Orientations) ====================
template <typename R>
struct ClosedTriResult {
    R F[4];
    R max_ward_resid;
    R furry_max_diff;
};

template <typename R>
ClosedTriResult<R> eval_closed_top_triangle(R mh2, R q2, R mt2, R mu2, int n_gl) {
    const R mt = Traits<R>::rsqrt(mt2);
    const R pa_q = (q2 - mh2) * R(0.5);
    const R pi = Traits<R>::pi();
    const R ge = Traits<R>::gamma_e();
    const R zeta2 = pi * pi / R(6);
    // Taylor coefficients of Gamma(1 + eps) through eps^3:
    // Gamma(1+eps) = 1 - gamma_E eps + 1/2 (gamma_E^2 + zeta_2) eps^2 + ...
    R gam[4];
    gam[0] = R(1);
    gam[1] = -ge;
    gam[2] = R(0.5) * (ge * ge + zeta2);
    gam[3] = R(0); // not needed for eps^0

    std::vector<R> xs, ws;
    gl01(n_gl, xs, ws);

    auto sdot = [&](R up, R uq, R vp, R vq) -> R {
        return (up * vq + uq * vp) * pa_q + uq * vq * q2;
    };

    // Accumulate moments for BOTH orientation 1 (a->b->c) and orientation 2 (Furry-reversed c'->b'->a')
    R M1[5][3] = {}, M2[5][3] = {};
    for (int ix = 0; ix < n_gl; ++ix) {
        R x = xs[ix], wx = ws[ix];
        R jac = R(1) - x;
        for (int it = 0; it < n_gl; ++it) {
            R t = xs[it], w = wx * ws[it];
            R y = jac * t;
            R z = jac * (R(1) - t);
            R Delta = mt2 - x * z * mh2 - x * y * q2;
            R invD = R(1) / Delta;
            R L = Traits<R>::rlog(mu2 * invD);

            // Orientation 1: a = P, b = P - p5, c = P - pa
            R ap = x + y, aq = -x;
            R bp = x + y - R(1), bq = R(1) - x;
            R cp = x + y - R(1), cq = -x;

            R cg1  = sdot(ap, aq, bp, bq) - sdot(ap, aq, cp, cq) - sdot(bp, bq, cp, cq) + mt2;
            R cpp1 = R(2) * ap * cp + R(2) * bp * cp;
            R cqq1 = R(2) * aq * cq + R(2) * bq * cq;
            R cpq1 = (ap * bq - aq * bp) + (ap * cq + aq * cp) + (bp * cq + bq * cp);
            R cqp1 = (aq * bp - ap * bq) + (aq * cp + ap * cq) + (bq * cp + bp * cq);

            // Orientation 2 (Furry reversal): reverse fermion loop arrow -> a'=-a, b'=-b, c'=-c,
            // Tr[gamma^mu (sl(c')+m) gamma^nu (sl(b')+m) (sl(a')+m)]
            // Notice: antisymmetric part flips sign under reversal of gamma order AND momenta -a,-b,-c keep quadratic terms identical:
            // Let's compute explicitly from T_rev^{mu nu} = Tr[gamma^mu (sl(c')+m) gamma^nu (sl(b')+m) (sl(a')+m)] / (4 m):
            //   c' b' term (between gamma^mu and gamma^nu): c'^mu b'^nu + c'^nu b'^mu - (c'.b') g^{mu nu}
            //   c' a' term: c'^mu a'^nu + c'^nu a'^mu - (c'.a') g^{mu nu}
            //   b' a' term (after gamma^nu, adjacent to gamma^mu): (b'.a') g^{mu nu} + b'^nu a'^mu - b'^mu a'^nu
            R ap2 = -ap, aq2 = -aq, bp2 = -bp, bq2 = -bq, cp2 = -cp, cq2 = -cq;
            R cg2  = sdot(bp2, bq2, ap2, aq2) - sdot(cp2, cq2, ap2, aq2) - sdot(cp2, cq2, bp2, bq2) + mt2;
            R cpp2 = R(2) * cp2 * bp2 + R(2) * cp2 * ap2;
            R cqq2 = R(2) * cq2 * bq2 + R(2) * cq2 * aq2;
            R cpq2 = (cp2 * bq2 + cq2 * bp2) + (cp2 * aq2 + cq2 * ap2) + (ap2 * bq2 - bp2 * aq2);
            R cqp2 = (cq2 * bp2 + cp2 * bq2) + (cq2 * ap2 + cp2 * aq2) + (bp2 * aq2 - ap2 * bq2);

            R w1[5] = {jac * (R(1) - cg1 * invD), jac * (-cpp1 * invD), jac * (-cpq1 * invD), jac * (-cqp1 * invD), jac * (-cqq1 * invD)};
            R w2[5] = {jac * (R(1) - cg2 * invD), jac * (-cpp2 * invD), jac * (-cpq2 * invD), jac * (-cqp2 * invD), jac * (-cqq2 * invD)};

            R Lk[3] = {R(1), L, R(0.5) * L * L};
            for (int k = 0; k < 3; ++k) {
                R fac = w * Lk[k];
                for (int c = 0; c < 5; ++c) {
                    M1[c][k] += fac * w1[c];
                    M2[c][k] += fac * w2[c];
                }
            }
        }
    }

    R pref = R(4) * mt / (R(16) * pi * pi);
    R ser1[5][3] = {}, ser2[5][3] = {};
    for (int c = 0; c < 5; ++c) {
        for (int n = 0; n < 3; ++n) {
            R s1 = R(0), s2 = R(0);
            for (int k = 0; k <= n; ++k) {
                s1 += M1[c][k] * gam[n - k];
                s2 += M2[c][k] * gam[n - k];
            }
            ser1[c][n] = pref * s1;
            ser2[c][n] = pref * s2;
        }
    }

    ClosedTriResult<R> out;
    out.max_ward_resid = R(0);
    out.furry_max_diff = R(0);
    for (int k = 0; k < 3; ++k) {
        R w1 = Traits<R>::rabs(ser1[0][k] + ser1[3][k] * pa_q);
        R w2 = Traits<R>::rabs(ser1[4][k]);
        R w3 = Traits<R>::rabs(ser1[1][k] * pa_q + ser1[2][k] * q2);
        out.max_ward_resid = std::max(out.max_ward_resid, std::max(w1, std::max(w2, w3)));
        R F1_val = ser1[0][k] / pa_q;
        R F2_val = ser2[0][k] / pa_q;
        out.furry_max_diff = std::max(out.furry_max_diff, Traits<R>::rabs(F1_val - F2_val) / Traits<R>::rabs(F1_val));
        out.F[k] = F1_val;
    }
    out.F[3] = R(0);
    return out;
}

// ==================== Born Amplitude, Projector, and Exact Algebraic 3t1g Numerator ====================
template <typename R>
struct Poly3 {
    Cpx<R> c0;
    Cpx<R> c1[4];
    Cpx<R> c2[4][4];
    Cpx<R> c3[4][4][4];
    Cpx<R> tr_c2;
    Cpx<R> tr_c3[4];
    R poly_self_check_rel;
    R born_ward_rel;
};

template <typename R>
Poly3<R> build_3t1g_poly_exact(
    const Vec4<R>& p1, const Vec4<R>& p2, const Vec4<R>& p3, const Vec4<R>& p4, const Vec4<R>& p5,
    R mt, const Vec4<R>& r1_ref, const Vec4<R>& r2_ref,
    int placement, // 1 for g1H, 2 for g2H
    int ord,       // 1 for q near t(p3), 2 for pb near t(p3)
    bool evanescent_hv,
    Vec4<R>& r1_out, Vec4<R>& r2_out, Vec4<R>& r3_out,
    R& s_tt_out, R& c24_out, R& neg_pv1_out, R& neg_pv2_out
) {
    DiracBasis<R> D;
    Mat4<R> I4 = Mat4<R>::eye();
    R mt2 = mt * mt;
    Cpx<R> Ii(R(0), R(1)), Mi(R(0), R(-1));

    auto SF = [&](const Vec4<R>& p) -> Mat4<R> {
        R denom = mdot(p, p) - mt2;
        Mat4<R> num = madd(D.slash(p), mscale(I4, Cpx<R>(mt, R(0))));
        return mscale(num, Cpx<R>(R(0), R(1) / denom));
    };

    // Born amplitudes B1[mu][nu], B2[mu][nu]
    Mat4<R> B1[4][4], B2[4][4];
    Mat4<R> vh = mscale(I4, Mi);
    Mat4<R> sf_35 = SF(vadd(p3, p5));
    Mat4<R> sf_35_1 = SF(vsub(vadd(p3, p5), p1));
    Mat4<R> sf_35_2 = SF(vsub(vadd(p3, p5), p2));
    Mat4<R> sf_3_1 = SF(vsub(p3, p1));
    Mat4<R> sf_3_2 = SF(vsub(p3, p2));
    Mat4<R> sf_3_1_5 = SF(vadd(vsub(p3, p1), p5));
    Mat4<R> sf_3_2_5 = SF(vadd(vsub(p3, p2), p5));
    Mat4<R> sf_m45 = SF(vneg(vadd(p4, p5)));

    Vec4<R> k = vadd(p1, p2);
    R kk = mdot(k, k);
    Vec4<R> mk = vneg(k);
    Vec4<R> d12 = vsub(p1, p2), d23 = vsub(p2, mk), d31 = vsub(mk, p1);

    Mat4<R> J_low[4];
    for (int rho = 0; rho < 4; ++rho) {
        J_low[rho] = madd(mmul(mmul(vh, sf_35), D.g_lo[rho]),
                          mmul(mmul(D.g_lo[rho], sf_m45), vh));
    }

    for (int mu = 0; mu < 4; ++mu) {
        Mat4<R> gmu = mscale(D.g_up[mu], Ii);
        for (int nu = 0; nu < 4; ++nu) {
            Mat4<R> gnu = mscale(D.g_up[nu], Ii);
            Mat4<R> m1 = madd(
                mmul(mmul(mmul(mmul(vh, sf_35), gmu), sf_35_1), gnu),
                madd(
                    mmul(mmul(mmul(mmul(gmu, sf_3_1), vh), sf_3_1_5), gnu),
                    mmul(mmul(mmul(mmul(gmu, sf_3_1), gnu), sf_m45), vh)
                )
            );
            Mat4<R> m2 = madd(
                mmul(mmul(mmul(mmul(vh, sf_35), gnu), sf_35_2), gmu),
                madd(
                    mmul(mmul(mmul(mmul(gnu, sf_3_2), vh), sf_3_2_5), gmu),
                    mmul(mmul(mmul(mmul(gnu, sf_3_2), gmu), sf_m45), vh)
                )
            );
            Mat4<R> ms;
            for (int rho = 0; rho < 4; ++rho) {
                R v3 = (mu == nu ? D.metric[mu] * d12[rho] : R(0))
                     + (nu == rho ? D.metric[nu] * d23[mu] : R(0))
                     + (rho == mu ? D.metric[rho] * d31[nu] : R(0));
                if (v3 != R(0)) {
                    ms = madd(ms, mscale(J_low[rho], Cpx<R>(R(0), -v3 / kk)));
                }
            }
            B1[mu][nu] = madd(m1, ms);
            B2[mu][nu] = msub(m2, ms);
        }
    }

    Mat4<R> P3 = madd(D.slash(p3), mscale(I4, Cpx<R>(mt, R(0))));
    Mat4<R> P4 = msub(D.slash(p4), mscale(I4, Cpx<R>(mt, R(0))));

    // Born Ward check: sum_mu p1_mu B1^{mu, nu} sandwiched between P3 and P4 (with nu contracted by p2_perp)
    // Even simpler: compute Tr[P3 (p1_mu B1^{mu,nu}) P4 g0 (p1_a B1^{a,b})^dag g0] * P2_{nu b}
    auto pol_low = [&](const Vec4<R>& p, const Vec4<R>& r, R out[4][4]) {
        R pr = mdot(p, r);
        for (int m = 0; m < 4; ++m) {
            for (int n = 0; n < 4; ++n) {
                R pu = (m == n ? -D.metric[m] : R(0)) + (p[m] * r[n] + r[m] * p[n]) / pr;
                out[m][n] = D.metric[m] * D.metric[n] * pu;
            }
        }
    };
    R P1_low[4][4], P2_low[4][4];
    pol_low(p1, r1_ref, P1_low);
    pol_low(p2, r2_ref, P2_low);

    // Quick Born Ward check: contract p1_mu (lowered) into B1^{mu nu}
    R ward_num = R(0), ward_den = R(0);
    for (int nu = 0; nu < 4; ++nu) {
        Mat4<R> W1;
        for (int mu = 0; mu < 4; ++mu) {
            R p1_lo = D.metric[mu] * p1[mu];
            W1 = madd(W1, mscale(B1[mu][nu], Cpx<R>(p1_lo, R(0))));
        }
        for (int nb = 0; nb < 4; ++nb) {
            Mat4<R> W2;
            for (int mu = 0; mu < 4; ++mu) {
                R p1_lo = D.metric[mu] * p1[mu];
                W2 = madd(W2, mscale(B1[mu][nb], Cpx<R>(p1_lo, R(0))));
            }
            Mat4<R> W2bar = mmul(mmul(D.g_up[0], mdag(W2)), D.g_up[0]);
            Cpx<R> trw = mtr(mmul(mmul(P3, W1), mmul(P4, W2bar)));
            ward_num += trw.re * P2_low[nu][nb];
        }
    }
    // Reference scale: Born |B1|^2
    for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) {
        Mat4<R> B1bar = mmul(mmul(D.g_up[0], mdag(B1[m][n])), D.g_up[0]);
        Cpx<R> trb = mtr(mmul(mmul(P3, B1[m][n]), mmul(P4, B1bar)));
        ward_den += Traits<R>::rabs(trb.re) * Traits<R>::rabs(P1_low[m][m] * P2_low[n][n]);
    }
    R born_ward_rel = Traits<R>::rsqrt(Traits<R>::rabs(ward_num) / std::max(ward_den, Traits<R>::eps_tol()));

    // Colour overlaps for 3t1g (exact rational!)
    R ov1, ov2;
    if (ord == 1) {
        ov1 = (placement == 1) ? R(1) / R(18) : R(5) / R(9);
        ov2 = (placement == 1) ? R(5) / R(9)  : R(1) / R(18);
    } else {
        ov1 = (placement == 1) ? R(5) / R(9)  : R(1) / R(18);
        ov2 = (placement == 1) ? R(1) / R(18) : R(5) / R(9);
    }

    // S_bar[m][n] = P4 @ (ov1 * Bbar1[m][n] + ov2 * Bbar2[m][n]) @ P3
    Mat4<R> S_bar[4][4];
    for (int m = 0; m < 4; ++m) {
        for (int n = 0; n < 4; ++n) {
            Mat4<R> Bb1 = mmul(mmul(D.g_up[0], mdag(B1[m][n])), D.g_up[0]);
            Mat4<R> Bb2 = mmul(mmul(D.g_up[0], mdag(B2[m][n])), D.g_up[0]);
            Mat4<R> Btot = madd(mscale(Bb1, Cpx<R>(ov1, R(0))), mscale(Bb2, Cpx<R>(ov2, R(0))));
            S_bar[m][n] = mmul(mmul(P4, Btot), P3);
        }
    }

    Vec4<R> pa = (placement == 1) ? p1 : p2;
    Vec4<R> pb = (placement == 1) ? p2 : p1;
    Vec4<R> q = vsub(pa, p5);
    R pa_q = mdot(pa, q);
    R q2 = mdot(q, q);
    R neg_q2 = -q2;

    // K[rho][alpha] = [(pa.q) delta_{rho}^{alpha} - pa_rho q^alpha] / q^2
    R Kmat[4][4];
    for (int r = 0; r < 4; ++r) {
        R pa_lo = D.metric[r] * pa[r];
        for (int a = 0; a < 4; ++a) {
            Kmat[r][a] = ((r == a ? pa_q : R(0)) - pa_lo * q[a]) / q2;
        }
    }

    Mat4<R> W[4][4]; // W[rho][lam]
    if (placement == 1) {
        R P_br[4][4] = {};
        for (int m = 0; m < 4; ++m)
            for (int r = 0; r < 4; ++r)
                for (int a = 0; a < 4; ++a) P_br[m][r] += P1_low[m][a] * Kmat[r][a];
        for (int r = 0; r < 4; ++r)
            for (int l = 0; l < 4; ++l)
                for (int m = 0; m < 4; ++m)
                    for (int n = 0; n < 4; ++n) {
                        R fac = P_br[m][r] * P2_low[n][l];
                        if (fac != R(0)) W[r][l] = madd(W[r][l], mscale(S_bar[m][n], Cpx<R>(fac, R(0))));
                    }
    } else {
        R P_br[4][4] = {};
        for (int n = 0; n < 4; ++n)
            for (int r = 0; r < 4; ++r)
                for (int a = 0; a < 4; ++a) P_br[n][r] += P2_low[n][a] * Kmat[r][a];
        for (int r = 0; r < 4; ++r)
            for (int l = 0; l < 4; ++l)
                for (int m = 0; m < 4; ++m)
                    for (int n = 0; n < 4; ++n) {
                        R fac = P1_low[m][l] * P_br[n][r];
                        if (fac != R(0)) W[r][l] = madd(W[r][l], mscale(S_bar[m][n], Cpx<R>(fac, R(0))));
                    }
    }

    // Build Wtilde[idx1][idx2] such that Tr[Wtilde[a][b] K1 gamma^a K2 gamma^b K3] = sum Tr[W M_box]
    // For ord=1: M^{rho,lam} = gamma_a K1 gamma^rho K2 gamma^lam K3 gamma^a => idx1=rho, idx2=lam
    // For ord=2: M^{rho,lam} = gamma_a K1 gamma^lam K2 gamma^rho K3 gamma^a => idx1=lam, idx2=rho
    // For evanescent_hv: no gamma_a ... gamma^a (instead K_i = -slash(l+r_i) + mt)
    Mat4<R> Wtilde[4][4];
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            Mat4<R> Wab = (ord == 1) ? W[a][b] : W[b][a];
            if (!evanescent_hv) {
                Mat4<R> acc;
                for (int g = 0; g < 4; ++g)
                    acc = madd(acc, mmul(mmul(D.g_up[g], Wab), D.g_lo[g]));
                Wtilde[a][b] = acc;
            } else {
                Wtilde[a][b] = Wab;
            }
        }
    }

    // Propagator shifts and kinematic invariants
    r1_out = p3;
    r3_out = vneg(p4);
    s_tt_out = mdot(vadd(p3, p4), vadd(p3, p4));
    if (ord == 1) {
        r2_out = vsub(p3, q);
        c24_out = R(2) * mdot(pb, p4);
        neg_pv1_out = neg_q2;
        neg_pv2_out = R(0);
    } else {
        r2_out = vsub(p3, pb);
        c24_out = R(2) * mdot(pb, p3);
        neg_pv1_out = R(0);
        neg_pv2_out = neg_q2;
    }

    // Exact algebraic expansion of K_i(l) = A_i + l^mu G_mu
    R sgn = evanescent_hv ? R(-1) : R(1);
    Mat4<R> A1 = madd(mscale(D.slash(r1_out), Cpx<R>(sgn, R(0))), mscale(I4, Cpx<R>(mt, R(0))));
    Mat4<R> A2 = madd(mscale(D.slash(r2_out), Cpx<R>(sgn, R(0))), mscale(I4, Cpx<R>(mt, R(0))));
    Mat4<R> A3 = madd(mscale(D.slash(r3_out), Cpx<R>(sgn, R(0))), mscale(I4, Cpx<R>(mt, R(0))));
    Mat4<R> G[4];
    for (int mu = 0; mu < 4; ++mu) G[mu] = mscale(D.g_lo[mu], Cpx<R>(sgn, R(0)));

    // Precompute Wg1[a][b] = Wtilde[a][b] (or multiply right-by-left cleanly):
    // Trace(Wtilde[a][b] X1 gamma^a X2 gamma^b X3) = Trace( (X3 Wtilde[a][b] X1 gamma^a) (X2 gamma^b) )
    Poly3<R> poly;
    poly.c0 = Cpx<R>();
    for (int i = 0; i < 4; ++i) {
        poly.c1[i] = Cpx<R>();
        for (int j = 0; j < 4; ++j) {
            poly.c2[i][j] = Cpx<R>();
            for (int l = 0; l < 4; ++l) poly.c3[i][j][l] = Cpx<R>();
        }
    }

    auto eval_triple = [&](const Mat4<R>& X1, const Mat4<R>& X2, const Mat4<R>& X3) -> Cpx<R> {
        Cpx<R> acc;
        for (int a = 0; a < 4; ++a) {
            Mat4<R> X1ga = mmul(X1, D.g_up[a]);
            Mat4<R> X1gaX2 = mmul(X1ga, X2);
            for (int b = 0; b < 4; ++b) {
                Mat4<R> M = mmul(mmul(X1gaX2, D.g_up[b]), X3);
                acc += mtr_mul(Wtilde[a][b], M);
            }
        }
        return acc;
    };

    // Degree 0
    poly.c0 = eval_triple(A1, A2, A3);

    // Degree 1
    for (int m = 0; m < 4; ++m) {
        poly.c1[m] = eval_triple(G[m], A2, A3) + eval_triple(A1, G[m], A3) + eval_triple(A1, A2, G[m]);
    }

    // Degree 2 (raw nonsymmetric, then symmetrize)
    Cpx<R> raw2[4][4];
    for (int m = 0; m < 4; ++m)
        for (int n = 0; n < 4; ++n)
            raw2[m][n] = eval_triple(G[m], G[n], A3) + eval_triple(G[m], A2, G[n]) + eval_triple(A1, G[m], G[n]);
    for (int m = 0; m < 4; ++m)
        for (int n = 0; n < 4; ++n)
            poly.c2[m][n] = (raw2[m][n] + raw2[n][m]) * R(0.5);

    // Degree 3 (raw, then fully symmetrize)
    Cpx<R> raw3[4][4][4];
    for (int m = 0; m < 4; ++m)
        for (int n = 0; n < 4; ++n)
            for (int l = 0; l < 4; ++l)
                raw3[m][n][l] = eval_triple(G[m], G[n], G[l]);
    for (int m = 0; m < 4; ++m)
        for (int n = 0; n < 4; ++n)
            for (int l = 0; l < 4; ++l)
                poly.c3[m][n][l] = (raw3[m][n][l] + raw3[m][l][n] + raw3[n][m][l]
                                  + raw3[n][l][m] + raw3[l][m][n] + raw3[l][n][m]) / R(6);

    // Metric contractions for B2
    poly.tr_c2 = Cpx<R>();
    for (int m = 0; m < 4; ++m) poly.tr_c2 += poly.c2[m][m] * D.metric[m];
    for (int r = 0; r < 4; ++r) {
        poly.tr_c3[r] = Cpx<R>();
        for (int m = 0; m < 4; ++m) poly.tr_c3[r] += poly.c3[m][m][r] * D.metric[m];
    }

    // Exact self-verification at a random scale-mt 4-vector!
    Vec4<R> lt = {R(0.73) * mt, R(-1.19) * mt, R(0.41) * mt, R(-0.87) * mt};
    Mat4<R> K1t = madd(mscale(D.slash(vadd(lt, r1_out)), Cpx<R>(sgn, R(0))), mscale(I4, Cpx<R>(mt, R(0))));
    Mat4<R> K2t = madd(mscale(D.slash(vadd(lt, r2_out)), Cpx<R>(sgn, R(0))), mscale(I4, Cpx<R>(mt, R(0))));
    Mat4<R> K3t = madd(mscale(D.slash(vadd(lt, r3_out)), Cpx<R>(sgn, R(0))), mscale(I4, Cpx<R>(mt, R(0))));
    Cpx<R> exact_t = eval_triple(K1t, K2t, K3t);
    Cpx<R> poly_t = poly.c0;
    for (int a = 0; a < 4; ++a) {
        poly_t += poly.c1[a] * lt[a];
        for (int b = 0; b < 4; ++b) {
            poly_t += poly.c2[a][b] * (lt[a] * lt[b]);
            for (int c = 0; c < 4; ++c) poly_t += poly.c3[a][b][c] * (lt[a] * lt[b] * lt[c]);
        }
    }
    poly.poly_self_check_rel = cabs(exact_t - poly_t) / std::max(cabs(exact_t), Traits<R>::eps_tol());
    poly.born_ward_rel = born_ward_rel;
    return poly;
}

// ==================== Exact Algebraic Numerator Helpers ====================
template <typename R>
inline void eval_a123_b01(
    const Poly3<R>& poly, const Vec4<R>& r1, const Vec4<R>& r2, const Vec4<R>& r3,
    const Cpx<R>& w, const Cpx<R>& wb, const Cpx<R>& u,
    Cpx<R>& a1, Cpx<R>& a2, Cpx<R>& a3, Cpx<R>& b0, Cpx<R>& b1
) {
    // V^mu = w*u*r1 + wb*r2 + w*(1-u)*r3
    Cpx<R> wu = w * u;
    Cpx<R> w1u = w * (Cpx<R>(R(1)) - u);
    Cpx<R> V[4];
    for (int m = 0; m < 4; ++m) V[m] = wu * r1[m] + wb * r2[m] + w1u * r3[m];

    Cpx<R> s1, s2, s3;
    for (int a = 0; a < 4; ++a) {
        s1 += poly.c1[a] * V[a];
        for (int b = 0; b < 4; ++b) {
            Cpx<R> Vab = V[a] * V[b];
            s2 += poly.c2[a][b] * Vab;
            for (int c = 0; c < 4; ++c) s3 += poly.c3[a][b][c] * (Vab * V[c]);
        }
    }
    a1 = -s1;
    a2 = s2;
    a3 = -s3;
    b0 = poly.tr_c2;
    Cpx<R> sb;
    for (int m = 0; m < 4; ++m) sb += poly.tr_c3[m] * V[m];
    b1 = sb * R(-3);
}

template <typename R>
inline void eval_pk_exact(
    const Poly3<R>& poly, const Vec4<R>& r1, const Vec4<R>& r2, const Vec4<R>& r3,
    R w, R wb, Cpx<R>& p0, Cpx<R>& p1, Cpx<R>& p2, Cpx<R>& p3
) {
    // V(u) = U0 + u * U1, with U0 = wb*r2 + w*r3, U1 = w*(r1 - r3)
    R U0[4], U1[4];
    for (int m = 0; m < 4; ++m) {
        U0[m] = wb * r2[m] + w * r3[m];
        U1[m] = w * (r1[m] - r3[m]);
    }
    Cpx<R> c1_0, c1_1;
    Cpx<R> c2_00, c2_01, c2_11;
    Cpx<R> c3_000, c3_001, c3_011, c3_111;
    for (int a = 0; a < 4; ++a) {
        c1_0 += poly.c1[a] * U0[a];
        c1_1 += poly.c1[a] * U1[a];
        for (int b = 0; b < 4; ++b) {
            c2_00 += poly.c2[a][b] * (U0[a] * U0[b]);
            c2_01 += poly.c2[a][b] * (U0[a] * U1[b]);
            c2_11 += poly.c2[a][b] * (U1[a] * U1[b]);
            for (int c = 0; c < 4; ++c) {
                c3_000 += poly.c3[a][b][c] * (U0[a] * U0[b] * U0[c]);
                c3_001 += poly.c3[a][b][c] * (U0[a] * U0[b] * U1[c]);
                c3_011 += poly.c3[a][b][c] * (U0[a] * U1[b] * U1[c]);
                c3_111 += poly.c3[a][b][c] * (U1[a] * U1[b] * U1[c]);
            }
        }
    }
    p0 = -c1_0 + c2_00 - c3_000;
    p1 = -c1_1 + c2_01 * R(2) - c3_001 * R(3);
    p2 = c2_11 - c3_011 * R(3);
    p3 = -c3_111;
}

// ==================== Stabilized Analytic lambda-kernels phi_k, psi_k ====================
template <typename R>
inline void eval_phi_psi(
    const Cpx<R>& A, const Cpx<R>& Q, int i0_sign,
    Cpx<R>& phi1, Cpx<R>& phi2, Cpx<R>& phi3,
    Cpx<R>& psi0, Cpx<R>& psi1
) {
    Cpx<R> B = Q - A;
    Cpx<R> z = B / A;
    if (cabs(z) < R(0.05)) {
        const int M = Traits<R>::taylor_terms();
        Cpx<R> s1, s2, s3, t0, t1;
        Cpx<R> zm(R(1), R(0));
        for (int m = 0; m < M; ++m) {
            R sgn = (m % 2 == 0) ? R(1) : R(-1);
            R mp1 = R(m + 1);
            s1 += zm * (sgn * mp1 / R(m + 2));
            s2 += zm * (sgn * mp1 / R(m + 3));
            s3 += zm * (sgn * mp1 / R(m + 4));
            t0 += zm * (sgn / R(m + 2));
            t1 += zm * (sgn / R(m + 3));
            zm = zm * z;
        }
        Cpx<R> invA = Cpx<R>(R(1)) / A;
        Cpx<R> invA2 = invA * invA;
        phi1 = s1 * invA2;
        phi2 = s2 * invA2;
        phi3 = s3 * invA2;
        psi0 = t0 * invA;
        psi1 = t1 * invA;
    } else {
        Cpx<R> L = clog_i0(Q, i0_sign) - clog_i0(A, i0_sign);
        Cpx<R> invB = Cpx<R>(R(1)) / B;
        Cpx<R> invB2 = invB * invB;
        Cpx<R> invB3 = invB2 * invB;
        Cpx<R> invB4 = invB2 * invB2;
        Cpx<R> BoQ = B / Q;
        phi1 = (L - BoQ) * invB2;
        phi2 = (B - A * L * R(2) + A * BoQ) * invB3;
        phi3 = (B * B * R(0.5) - A * B * R(2) + A * A * L * R(3) - A * A * BoQ) * invB4;
        psi0 = (B - A * L) * invB2;
        psi1 = (B * B * R(0.5) - A * B + A * A * L) * invB3;
    }
}

template <typename R>
inline void eval_phi_no_invQ_and_psi(
    const Cpx<R>& A, const Cpx<R>& Q, int i0_sign,
    Cpx<R>& phi1, Cpx<R>& phi2, Cpx<R>& phi3,
    Cpx<R>& psi0, Cpx<R>& psi1
) {
    Cpx<R> B = Q - A;
    Cpx<R> z = B / A;
    if (cabs(z) < R(0.05)) {
        eval_phi_psi(A, Q, i0_sign, phi1, phi2, phi3, psi0, psi1);
        Cpx<R> sub = Cpx<R>(R(1)) / (A * Q);
        phi1 -= sub;
        phi2 -= sub;
        phi3 -= sub;
    } else {
        Cpx<R> L = clog_i0(Q, i0_sign) - clog_i0(A, i0_sign);
        Cpx<R> invB = Cpx<R>(R(1)) / B;
        Cpx<R> invB2 = invB * invB;
        Cpx<R> invB3 = invB2 * invB;
        Cpx<R> invB4 = invB2 * invB2;
        Cpx<R> invA = Cpx<R>(R(1)) / A;
        phi1 = (L * invB - invA) * invB;
        phi2 = (B - A * L * R(2)) * invB3 + (A - B) * invA * invB2;
        phi3 = (B * B * R(0.5) - A * B * R(2) + A * A * L * R(3)) * invB4
             - (A * A - A * B + B * B) * invA * invB3;
        psi0 = (B - A * L) * invB2;
        psi1 = (B * B * R(0.5) - A * B + A * A * L) * invB3;
    }
}

// ==================== Box Integration Result ====================
template <typename R>
struct BoxResult {
    Cpx<R> I_m1;
    Cpx<R> I_0;
    R diag_corner_cauchy_rel;
};

// ==================== Method B (PRIMARY): Complex-wb Polygonal Contour ====================
template <typename R>
BoxResult<R> integrate_3t1g_methodB(
    R mt2, R s_tt, R c24, R neg_pv1, R neg_pv2, R mu2,
    const Poly3<R>& poly, const Vec4<R>& r1, const Vec4<R>& r2, const Vec4<R>& r3,
    int n_wb, int n_u, R eta_w_scale, R eta_u, R alpha1, R tsplit_mult, int i0_sign
) {
    const R pi = Traits<R>::pi();
    const R ge = Traits<R>::gamma_e();
    const R neg_q2 = neg_pv1 + neg_pv2; // one is -q^2, the other is 0
    const R sqrt_s = Traits<R>::rsqrt(s_tt);
    const R mt = Traits<R>::rsqrt(mt2);
    const R beta_tt = Traits<R>::rsqrt(R(1) - R(4) * mt2 / s_tt);

    // Exact closed-form wb_crit
    const R wb_crit = sqrt_s * (sqrt_s - R(2) * mt) / (s_tt + neg_q2);
    const R wb1 = alpha1 * wb_crit;
    const R t_split = std::min(R(0.45), std::max(wb_crit * R(1.5), tsplit_mult * wb_crit));
    const R eta_w = eta_w_scale * wb_crit;
    const R um_crit = (neg_pv1 > R(0))
        ? (mt / ((R(1) - wb_crit) * sqrt_s))
        : (R(1) - mt / ((R(1) - wb_crit) * sqrt_s));

    std::vector<R> xw, ww, xu, wu;
    gl01(n_wb, xw, ww);
    gl01(n_u, xu, wu);

    // Exact analytic I0(0) = int_0^1 du / (mt2 - u(1-u) s_tt + i0_sign*i0)
    // For i0_sign = -1 (causal -i0): (2/(s_tt*beta_tt)) * (ln((1-beta)/(1+beta)) + i*pi)
    Cpx<R> I0_at_0 = Cpx<R>(Traits<R>::rlog((R(1) - beta_tt) / (R(1) + beta_tt)), -R(i0_sign) * pi)
                   * (R(2) / (s_tt * beta_tt));
    Cpx<R> I0_f0 = I0_at_0 / c24;
    Cpx<R> a0 = poly.c0;

    // 1D u-integral for I0_f1 on symmetric split contour around u_m = 0.5
    R h_u_eff = -R(i0_sign) * eta_u;
    Cpx<R> I0_f1;
    R log_mu2 = Traits<R>::rlog(mu2);
    R log_c24 = Traits<R>::rlog(c24);
    for (int iu = 0; iu < n_u; ++iu) {
        R x = xu[iu], wx = wu[iu];
        // Left half [0, 0.5]
        {
            Cpx<R> u(R(0.5) * x, h_u_eff * R(0.5) * x * (R(1) - x));
            Cpx<R> du(R(0.5), h_u_eff * R(0.5) * (R(1) - R(2) * x));
            Cpx<R> Q0 = Cpx<R>(mt2) - u * (Cpx<R>(R(1)) - u) * s_tt;
            Cpx<R> L0 = Cpx<R>(log_mu2 - R(2) * log_c24 - ge) + clog_i0(Q0, i0_sign);
            I0_f1 += (wx * du) * L0 / (Q0 * c24);
        }
        // Right half [0.5, 1]
        {
            Cpx<R> u(R(0.5) + R(0.5) * x, -h_u_eff * R(0.5) * x * (R(1) - x));
            Cpx<R> du(R(0.5), -h_u_eff * R(0.5) * (R(1) - R(2) * x));
            Cpx<R> Q0 = Cpx<R>(mt2) - u * (Cpx<R>(R(1)) - u) * s_tt;
            Cpx<R> L0 = Cpx<R>(log_mu2 - R(2) * log_c24 - ge) + clog_i0(Q0, i0_sign);
            I0_f1 += (wx * du) * L0 / (Q0 * c24);
        }
    }

    Cpx<R> c_m1 = a0 * I0_f0 * R(-0.5);
    Cpx<R> c_0  = a0 * I0_f1 * R(-0.5);

    // Helper: evaluate inner u-integral F(wb) for any complex wb, either with split u-contour or real u!
    auto eval_F_wb = [&](const Cpx<R>& wb, bool use_split_u, R um_split, bool use_exact_wb0_sub) -> Cpx<R> {
        Cpx<R> w = Cpx<R>(R(1)) - wb;
        Cpx<R> A = wb * c24;
        Cpx<R> c0 = Cpx<R>(mt2) + w * wb * neg_pv2;
        Cpx<R> c1 = w * wb * (neg_pv1 - neg_pv2) - w * w * s_tt;
        Cpx<R> c2 = w * w * s_tt;

        Cpx<R> sum_sub, sum_k123, sum_b2;
        auto accum_u = [&](const Cpx<R>& u, const Cpx<R>& wdu) {
            Cpx<R> Q = c0 + u * (c1 + u * c2);
            if (use_exact_wb0_sub) {
                // Exact cancellation-free integrand for (w*I0(wb) - I0(0))/wb:
                // - [mt2 + w*(u*P1 + (1-u)*P2 + u*(1-u)*s_tt)] / (Q * Q0)
                Cpx<R> omu = Cpx<R>(R(1)) - u;
                Cpx<R> Q0 = Cpx<R>(mt2) - u * omu * s_tt;
                Cpx<R> num = Cpx<R>(mt2) + w * (u * neg_pv1 + omu * neg_pv2 + u * omu * s_tt);
                sum_sub -= wdu * num / (Q * Q0);
            } else {
                sum_sub += wdu / Q;
            }
            Cpx<R> a1, a2, a3, b0, b1;
            eval_a123_b01(poly, r1, r2, r3, w, wb, u, a1, a2, a3, b0, b1);
            Cpx<R> p1, p2, p3, q0, q1;
            eval_phi_psi(A, Q, i0_sign, p1, p2, p3, q0, q1);
            sum_k123 += wdu * (a1 * p1 + a2 * p2 + a3 * p3);
            sum_b2   += wdu * (b0 * q0 + b1 * q1);
        };

        if (use_split_u) {
            R um = um_split;
            R omum = R(1) - um;
            for (int iu = 0; iu < n_u; ++iu) {
                R x = xu[iu], wx = wu[iu];
                Cpx<R> ua(um * x, h_u_eff * um * x * (R(1) - x));
                Cpx<R> dua(um, h_u_eff * um * (R(1) - R(2) * x));
                accum_u(ua, wx * dua);
                Cpx<R> ub(um + omum * x, -h_u_eff * omum * x * (R(1) - x));
                Cpx<R> dub(omum, -h_u_eff * omum * (R(1) - R(2) * x));
                accum_u(ub, wx * dub);
            }
        } else {
            R um = um_split;
            R omum = R(1) - um;
            for (int iu = 0; iu < n_u; ++iu) {
                R x = xu[iu], wx = wu[iu];
                accum_u(Cpx<R>(um * x), Cpx<R>(wx * um));
                accum_u(Cpx<R>(um + omum * x), Cpx<R>(wx * omum));
            }
        }

        Cpx<R> term_sub;
        if (use_exact_wb0_sub) {
            term_sub = a0 * sum_sub / c24;
        } else {
            term_sub = a0 * (w * sum_sub / c24 - I0_f0) / wb;
        }
        return term_sub + w * (sum_k123 - sum_b2 * R(0.5));
    };

    // Helper for um(Re wb)
    auto get_um_real = [&](R wb_r) -> R {
        R w_r = R(1) - wb_r;
        R c1_r = w_r * wb_r * (neg_pv1 - neg_pv2) - w_r * w_r * s_tt;
        R c2_r = w_r * w_r * s_tt;
        R um = -c1_r / (R(2) * c2_r);
        return std::max(R(0.05), std::min(R(0.95), um));
    };

    // Seg 1: Real wb in [0, wb1], mapped via wb = wb1 * exp(-s), s in [0, 6] U [6, 22] U [22, S_max]
    const R s_1 = R(6), s_2 = R(22), s_max = Traits<R>::s_max();
    auto run_exp_panel = [&](R sa, R sb) -> Cpx<R> {
        Cpx<R> acc;
        R ds = sb - sa;
        for (int i = 0; i < n_wb; ++i) {
            R s = sa + ds * xw[i];
            R wb_r = wb1 * Traits<R>::rexp(-s);
            R dwb = ds * wb_r;
            R um = get_um_real(wb_r);
            acc += (ww[i] * dwb) * eval_F_wb(Cpx<R>(wb_r), true, um, true);
        }
        return acc;
    };
    c_0 += run_exp_panel(R(0), s_1);
    c_0 += run_exp_panel(s_1, s_2);
    c_0 += run_exp_panel(s_2, s_max);

    // Seg 2: Vertical leg wb1 -> wb1 + i * i0_sign * eta_w (using split u-contour)
    {
        R um1 = get_um_real(wb1);
        Cpx<R> dwb_dir(R(0), R(i0_sign) * eta_w);
        for (int i = 0; i < n_wb; ++i) {
            Cpx<R> wb(wb1, R(i0_sign) * eta_w * xw[i]);
            c_0 += (ww[i] * dwb_dir) * eval_F_wb(wb, true, um1, false);
        }
    }

    // Corner Cauchy diagnostic at wb_corner = wb1 + i * i0_sign * eta_w:
    // split u-contour vs real u-contour MUST agree to full precision!
    Cpx<R> wb_corner(wb1, R(i0_sign) * eta_w);
    Cpx<R> F_corner_split = eval_F_wb(wb_corner, true, get_um_real(wb1), false);
    Cpx<R> F_corner_real  = eval_F_wb(wb_corner, false, um_crit, false);
    R corner_cauchy_rel = cabs(F_corner_split - F_corner_real) / std::max(cabs(F_corner_real), Traits<R>::eps_tol());

    // Seg 3: Horizontal leg wb1 + i*i0_sign*eta_w -> t_split + i*i0_sign*eta_w (REAL u!)
    {
        R len = t_split - wb1;
        for (int i = 0; i < n_wb; ++i) {
            Cpx<R> wb(wb1 + len * xw[i], R(i0_sign) * eta_w);
            c_0 += (ww[i] * len) * eval_F_wb(wb, false, um_crit, false);
        }
    }

    // Seg 4: Vertical leg t_split + i*i0_sign*eta_w -> t_split (REAL u!)
    {
        Cpx<R> dwb_dir(R(0), -R(i0_sign) * eta_w);
        for (int i = 0; i < n_wb; ++i) {
            Cpx<R> wb(t_split, R(i0_sign) * eta_w * (R(1) - xw[i]));
            c_0 += (ww[i] * dwb_dir) * eval_F_wb(wb, false, um_crit, false);
        }
    }

    // Seg 5: Real leg [t_split, 1] (REAL u, Q > 0 strictly everywhere, zero division by c2!)
    {
        R len = R(1) - t_split;
        for (int i = 0; i < n_wb; ++i) {
            Cpx<R> wb(t_split + len * xw[i], R(0));
            c_0 += (ww[i] * len) * eval_F_wb(wb, false, um_crit, false);
        }
    }

    R norm = R(16) * pi * pi;
    return {c_m1 / norm, c_0 / norm, corner_cauchy_rel};
}

// ==================== Method A (ALT 1): Pinch-Desingularized Real-wb ====================
template <typename R>
BoxResult<R> integrate_3t1g_methodA(
    R mt2, R s_tt, R c24, R neg_pv1, R neg_pv2, R mu2,
    const Poly3<R>& poly, const Vec4<R>& r1, const Vec4<R>& r2, const Vec4<R>& r3,
    int n_wb, int n_u, R eta_u, int i0_sign
) {
    const R pi = Traits<R>::pi();
    const R ge = Traits<R>::gamma_e();
    const R neg_q2 = neg_pv1 + neg_pv2;
    const R sqrt_s = Traits<R>::rsqrt(s_tt);
    const R mt = Traits<R>::rsqrt(mt2);
    const R beta_tt = Traits<R>::rsqrt(R(1) - R(4) * mt2 / s_tt);

    const R wb_crit = sqrt_s * (sqrt_s - R(2) * mt) / (s_tt + neg_q2);
    const R wb_ext  = sqrt_s * (sqrt_s + R(2) * mt) / (s_tt + neg_q2);
    const R wb1 = R(0.5) * wb_crit;
    // Ensure t_split < wb_ext so disc < 0 throughout Panel 3!
    const R t_split = std::min(R(0.5) * (wb_crit + std::min(R(1), wb_ext)), std::min(R(0.35), R(3) * wb_crit));
    const R um_crit = (neg_pv1 > R(0))
        ? (mt / ((R(1) - wb_crit) * sqrt_s))
        : (R(1) - mt / ((R(1) - wb_crit) * sqrt_s));

    std::vector<R> xw, ww, xu, wu;
    gl01(n_wb, xw, ww);
    gl01(n_u, xu, wu);

    Cpx<R> I0_at_0 = Cpx<R>(Traits<R>::rlog((R(1) - beta_tt) / (R(1) + beta_tt)), -R(i0_sign) * pi)
                   * (R(2) / (s_tt * beta_tt));
    Cpx<R> I0_f0 = I0_at_0 / c24;
    Cpx<R> a0 = poly.c0;
    R h_u_eff = -R(i0_sign) * eta_u;
    R log_mu2 = Traits<R>::rlog(mu2);
    R log_c24 = Traits<R>::rlog(c24);

    // I0_f1
    Cpx<R> I0_f1;
    for (int iu = 0; iu < n_u; ++iu) {
        R x = xu[iu], wx = wu[iu];
        {
            Cpx<R> u(R(0.5) * x, h_u_eff * R(0.5) * x * (R(1) - x));
            Cpx<R> du(R(0.5), h_u_eff * R(0.5) * (R(1) - R(2) * x));
            Cpx<R> Q0 = Cpx<R>(mt2) - u * (Cpx<R>(R(1)) - u) * s_tt;
            Cpx<R> L0 = Cpx<R>(log_mu2 - R(2) * log_c24 - ge) + clog_i0(Q0, i0_sign);
            I0_f1 += (wx * du) * L0 / (Q0 * c24);
        }
        {
            Cpx<R> u(R(0.5) + R(0.5) * x, -h_u_eff * R(0.5) * x * (R(1) - x));
            Cpx<R> du(R(0.5), -h_u_eff * R(0.5) * (R(1) - R(2) * x));
            Cpx<R> Q0 = Cpx<R>(mt2) - u * (Cpx<R>(R(1)) - u) * s_tt;
            Cpx<R> L0 = Cpx<R>(log_mu2 - R(2) * log_c24 - ge) + clog_i0(Q0, i0_sign);
            I0_f1 += (wx * du) * L0 / (Q0 * c24);
        }
    }

    Cpx<R> c_m1 = a0 * I0_f0 * R(-0.5);
    Cpx<R> c_0  = a0 * I0_f1 * R(-0.5);

    // Panel 1: [0, wb1], exponential map + exact wb->0 cancellation-free sub + unsplit phi_k
    const R s_1 = R(6), s_2 = R(22), s_max = Traits<R>::s_max();
    auto run_panel1 = [&](R sa, R sb) {
        R ds = sb - sa;
        for (int i = 0; i < n_wb; ++i) {
            R s = sa + ds * xw[i];
            R wb = wb1 * Traits<R>::rexp(-s);
            R w = R(1) - wb;
            R wt = ww[i] * ds * wb;
            R c0 = mt2 + w * wb * neg_pv2;
            R c1 = w * wb * (neg_pv1 - neg_pv2) - w * w * s_tt;
            R c2 = w * w * s_tt;
            R um = std::max(R(0.05), std::min(R(0.95), -c1 / (R(2) * c2)));
            R omum = R(1) - um;
            Cpx<R> A(c24 * wb, R(0));
            Cpx<R> sum_sub, sum_k123, sum_b2;
            auto acc = [&](const Cpx<R>& u, const Cpx<R>& wdu) {
                Cpx<R> Q = Cpx<R>(c0) + u * (Cpx<R>(c1) + u * c2);
                Cpx<R> omu = Cpx<R>(R(1)) - u;
                Cpx<R> Q0 = Cpx<R>(mt2) - u * omu * s_tt;
                Cpx<R> num = Cpx<R>(mt2) + w * (u * neg_pv1 + omu * neg_pv2 + u * omu * s_tt);
                sum_sub -= wdu * num / (Q * Q0);
                Cpx<R> a1, a2, a3, b0, b1;
                eval_a123_b01(poly, r1, r2, r3, Cpx<R>(w), Cpx<R>(wb), u, a1, a2, a3, b0, b1);
                Cpx<R> p1, p2, p3, q0, q1;
                eval_phi_psi(A, Q, i0_sign, p1, p2, p3, q0, q1);
                sum_k123 += wdu * (a1 * p1 + a2 * p2 + a3 * p3);
                sum_b2   += wdu * (b0 * q0 + b1 * q1);
            };
            for (int iu = 0; iu < n_u; ++iu) {
                R x = xu[iu], wx = wu[iu];
                acc({um * x, h_u_eff * um * x * (R(1) - x)}, {wx * um, wx * h_u_eff * um * (R(1) - R(2) * x)});
                acc({um + omum * x, -h_u_eff * omum * x * (R(1) - x)}, {wx * omum, -wx * h_u_eff * omum * (R(1) - R(2) * x)});
            }
            c_0 += wt * (a0 * sum_sub / c24 + w * (sum_k123 - sum_b2 * R(0.5)));
        }
    };
    run_panel1(R(0), s_1);
    run_panel1(s_1, s_2);
    run_panel1(s_2, s_max);

    // Panel 2: [wb1, wb_crit], quadratic pinch map wb = wb_crit - dL * t^2 (disc > 0, roots in (0,1))
    {
        R dL = wb_crit - wb1;
        R inv_sqrt2 = R(1) / Traits<R>::rsqrt(R(2));
        // Ray direction e^{-i*pi/4} for causal (-i0), e^{+i*pi/4} for wrong-sheet (+i0):
        // Wait: for causal (-i0), u_a goes UP (Im > 0), so u = um - r * e^{-i*pi/4} has Im(u) = +r/sqrt(2) > 0!
        // And u_b goes DOWN (Im < 0), so u = um + r * e^{-i*pi/4} has Im(u) = -r/sqrt(2) < 0!
        // For wrong-sheet (+i0), flip Im sign: e^{+i*pi/4}!
        Cpx<R> ray_dir(inv_sqrt2, R(i0_sign) * inv_sqrt2); // i0_sign=-1 => (1/sqrt2, -1/sqrt2) = e^{-i pi/4}

        for (int i = 0; i < n_wb; ++i) {
            R t = xw[i];
            R wb = wb_crit - dL * t * t;
            R w = R(1) - wb;
            R dwb_no_t = R(2) * dL; // dwb = dwb_no_t * t * dt
            R wt_no_t = ww[i] * dwb_no_t;
            R wt = wt_no_t * t;

            R c0 = mt2 + w * wb * neg_pv2;
            R c1 = w * wb * (neg_pv1 - neg_pv2) - w * w * s_tt;
            R c2 = w * w * s_tt;
            // Exact zero-cancellation sqrt(disc) = sd_no_t * t
            R sd_no_t = w * (s_tt + neg_q2) * Traits<R>::rsqrt(dL * (wb_ext - wb));
            R sd = sd_no_t * t;
            R um = -c1 / (R(2) * c2);
            R delta = sd / (R(2) * c2);
            R u1 = um - delta;
            R u2 = um + delta;

            // Exact t * I0 (finite as t -> 0!):
            // I0 = (1/sd) * [ ln((1-u2)/u2) - ln((1-u1)/u1) - i0_sign * 2*pi*i ]
            // Rewrite ln((1-u2)/u2) - ln((1-u1)/u1) = ln(1 - 2*delta/(1-u1)) - ln(1 + 2*delta/u1) -> O(delta) = O(t)!
            R re_log = Traits<R>::rlog(((R(1) - u2) * u1) / ((R(1) - u1) * u2));
            Cpx<R> tI0 = Cpx<R>(re_log, -R(i0_sign) * R(2) * pi) / sd_no_t;
            // Moments t * Im (well-conditioned since c2 ~ O(10^5) on Panel 2!):
            R Q0 = c0, Q1 = c0 + c1 + c2;
            R logQ = Traits<R>::rlog(Q1 / Q0);
            Cpx<R> tI1 = (Cpx<R>(t * logQ) - tI0 * c1) / (R(2) * c2);
            Cpx<R> tI2 = (Cpx<R>(t) - tI1 * c1 - tI0 * c0) / c2;
            Cpx<R> tI3 = (Cpx<R>(t * R(0.5)) - tI2 * c1 - tI1 * c0) / c2;

            // Subtraction term (using tI0 so 0/0 never happens!)
            c_0 += wt_no_t * a0 * (w * tI0 / c24 - I0_f0 * t) / wb;

            // Analytic pole_k123 using exact algebraic p0..p3
            Cpx<R> p0, p1, p2, p3;
            eval_pk_exact(poly, r1, r2, r3, w, wb, p0, p1, p2, p3);
            c_0 += wt_no_t * w * (p0 * tI0 + p1 * tI1 + p2 * tI2 + p3 * tI3) / (c24 * wb);

            // Remainder rem_k123 + b2 using 4-ray desingularized u-path (sinh map near um!)
            R RL = R(0.5) * um;
            R RR = R(0.5) * (R(1) - um);
            Cpx<R> u_L = Cpx<R>(um) - ray_dir * RL;
            Cpx<R> u_R = Cpx<R>(um) + ray_dir * RR;
            R thL_max = Traits<R>::rasinh(RL / delta);
            R thR_max = Traits<R>::rasinh(RR / delta);

            Cpx<R> A(c24 * wb, R(0));
            Cpx<R> sum_rem, sum_b2;
            auto acc_rem = [&](const Cpx<R>& u, const Cpx<R>& wdu, const Cpx<R>& Q) {
                Cpx<R> a1, a2, a3, b0, b1;
                eval_a123_b01(poly, r1, r2, r3, Cpx<R>(w), Cpx<R>(wb), u, a1, a2, a3, b0, b1);
                Cpx<R> f1, f2, f3, g0, g1;
                eval_phi_no_invQ_and_psi(A, Q, i0_sign, f1, f2, f3, g0, g1);
                sum_rem += wdu * (a1 * f1 + a2 * f2 + a3 * f3);
                sum_b2  += wdu * (b0 * g0 + b1 * g1);
            };

            for (int iu = 0; iu < n_u; ++iu) {
                R x = xu[iu], wx = wu[iu];
                // Ray 1: 0 -> u_L
                {
                    Cpx<R> u = u_L * x;
                    Cpx<R> Q = Cpx<R>(c0) + u * (Cpx<R>(c1) + u * c2);
                    acc_rem(u, u_L * wx, Q);
                }
                // Ray 2: u_L -> um via r = delta*sinh(th), u = um - r * ray_dir (du/dr = -ray_dir, int from RL to 0 => +ray_dir * dr)
                {
                    R th = thL_max * x;
                    R sh = Traits<R>::rsinh(th), ch = Traits<R>::rcosh(th);
                    R r = delta * sh;
                    Cpx<R> u = Cpx<R>(um) - ray_dir * r;
                    Cpx<R> wdu = ray_dir * (wx * thL_max * delta * ch);
                    // Exact cancellation-free Q = c2 * ((u-um)^2 - delta^2) = c2 * (-delta^2 + i*i0_sign*r^2)
                    Cpx<R> Q(-c2 * delta * delta, R(i0_sign) * c2 * r * r);
                    acc_rem(u, wdu, Q);
                }
                // Ray 3: um -> u_R via r = delta*sinh(th), u = um + r * ray_dir (du = +ray_dir * dr)
                {
                    R th = thR_max * x;
                    R sh = Traits<R>::rsinh(th), ch = Traits<R>::rcosh(th);
                    R r = delta * sh;
                    Cpx<R> u = Cpx<R>(um) + ray_dir * r;
                    Cpx<R> wdu = ray_dir * (wx * thR_max * delta * ch);
                    Cpx<R> Q(-c2 * delta * delta, R(i0_sign) * c2 * r * r);
                    acc_rem(u, wdu, Q);
                }
                // Ray 4: u_R -> 1
                {
                    Cpx<R> dir = Cpx<R>(R(1)) - u_R;
                    Cpx<R> u = u_R + dir * x;
                    Cpx<R> Q = Cpx<R>(c0) + u * (Cpx<R>(c1) + u * c2);
                    acc_rem(u, dir * wx, Q);
                }
            }
            c_0 += wt * w * (sum_rem - sum_b2 * R(0.5));
        }
    }

    // Panel 3: [wb_crit, t_split], quadratic pinch map wb = wb_crit + dR * t^2 (disc < 0, Q > 0 on [0,1])
    {
        R dR = t_split - wb_crit;
        for (int i = 0; i < n_wb; ++i) {
            R t = xw[i];
            R wb = wb_crit + dR * t * t;
            R w = R(1) - wb;
            R dwb_no_t = R(2) * dR;
            R wt_no_t = ww[i] * dwb_no_t;
            R wt = wt_no_t * t;

            R c0 = mt2 + w * wb * neg_pv2;
            R c1 = w * wb * (neg_pv1 - neg_pv2) - w * w * s_tt;
            R c2 = w * w * s_tt;
            // Exact zero-cancellation sqrt(-disc) = sd_no_t * t
            R sd_no_t = w * (s_tt + neg_q2) * Traits<R>::rsqrt(dR * (wb_ext - wb));
            R sd = sd_no_t * t;
            R um = -c1 / (R(2) * c2);
            R delta0 = sd / (R(2) * c2);

            // Exact t * I0 (real, finite as t -> 0!):
            // I0 = (2/sd) * [ atan((2*c2+c1)/sd) - atan(c1/sd) ]
            R tI0_r = (R(2) / sd_no_t) * (Traits<R>::ratan((R(2) * c2 + c1) / sd) - Traits<R>::ratan(c1 / sd));
            Cpx<R> tI0(tI0_r, R(0));
            R Q0 = c0, Q1 = c0 + c1 + c2;
            R logQ = Traits<R>::rlog(Q1 / Q0);
            Cpx<R> tI1((t * logQ - c1 * tI0_r) / (R(2) * c2), R(0));
            Cpx<R> tI2((t - c1 * tI1.re - c0 * tI0_r) / c2, R(0));
            Cpx<R> tI3((t * R(0.5) - c1 * tI2.re - c0 * tI1.re) / c2, R(0));

            c_0 += wt_no_t * a0 * (w * tI0 / c24 - I0_f0 * t) / wb;
            Cpx<R> p0, p1, p2, p3;
            eval_pk_exact(poly, r1, r2, r3, w, wb, p0, p1, p2, p3);
            c_0 += wt_no_t * w * (p0 * tI0 + p1 * tI1 + p2 * tI2 + p3 * tI3) / (c24 * wb);

            // Remainder rem_k123 + b2 on REAL u with sinh map around um: u = um +/- delta0 * sinh(th)!
            R thL_max = Traits<R>::rasinh(um / delta0);
            R thR_max = Traits<R>::rasinh((R(1) - um) / delta0);
            R Qmin = c2 * delta0 * delta0;
            Cpx<R> A(c24 * wb, R(0));
            Cpx<R> sum_rem, sum_b2;
            auto acc_rem = [&](R u_r, R wdu_r, R Q_r) {
                Cpx<R> a1, a2, a3, b0, b1;
                eval_a123_b01(poly, r1, r2, r3, Cpx<R>(w), Cpx<R>(wb), Cpx<R>(u_r), a1, a2, a3, b0, b1);
                Cpx<R> f1, f2, f3, g0, g1;
                eval_phi_no_invQ_and_psi(A, Cpx<R>(Q_r), i0_sign, f1, f2, f3, g0, g1);
                sum_rem += (a1 * f1 + a2 * f2 + a3 * f3) * wdu_r;
                sum_b2  += (b0 * g0 + b1 * g1) * wdu_r;
            };
            for (int iu = 0; iu < n_u; ++iu) {
                R x = xu[iu], wx = wu[iu];
                {
                    R th = thL_max * x;
                    R sh = Traits<R>::rsinh(th), ch = Traits<R>::rcosh(th);
                    acc_rem(um - delta0 * sh, wx * thL_max * delta0 * ch, Qmin * ch * ch);
                }
                {
                    R th = thR_max * x;
                    R sh = Traits<R>::rsinh(th), ch = Traits<R>::rcosh(th);
                    acc_rem(um + delta0 * sh, wx * thR_max * delta0 * ch, Qmin * ch * ch);
                }
            }
            c_0 += wt * w * (sum_rem - sum_b2 * R(0.5));
        }
    }

    // Panel 4: [t_split, 1], real wb, real u, unsplit phi_k/psi_k (zero int_um_inv_quad_01!)
    {
        R len = R(1) - t_split;
        for (int i = 0; i < n_wb; ++i) {
            R wb = t_split + len * xw[i];
            R w = R(1) - wb;
            R wt = ww[i] * len;
            R c0 = mt2 + w * wb * neg_pv2;
            R c1 = w * wb * (neg_pv1 - neg_pv2) - w * w * s_tt;
            R c2 = w * w * s_tt;
            Cpx<R> A(c24 * wb, R(0));
            Cpx<R> sum_invQ, sum_k123, sum_b2;
            R omum = R(1) - um_crit;
            auto acc = [&](R u_r, R wdu_r) {
                R Q_r = c0 + u_r * (c1 + u_r * c2);
                sum_invQ += Cpx<R>(wdu_r / Q_r, R(0));
                Cpx<R> a1, a2, a3, b0, b1;
                eval_a123_b01(poly, r1, r2, r3, Cpx<R>(w), Cpx<R>(wb), Cpx<R>(u_r), a1, a2, a3, b0, b1);
                Cpx<R> p1, p2, p3, q0, q1;
                eval_phi_psi(A, Cpx<R>(Q_r), i0_sign, p1, p2, p3, q0, q1);
                sum_k123 += (a1 * p1 + a2 * p2 + a3 * p3) * wdu_r;
                sum_b2   += (b0 * q0 + b1 * q1) * wdu_r;
            };
            for (int iu = 0; iu < n_u; ++iu) {
                R x = xu[iu], wx = wu[iu];
                acc(um_crit * x, wx * um_crit);
                acc(um_crit + omum * x, wx * omum);
            }
            c_0 += wt * (a0 * (w * sum_invQ / c24 - I0_f0) / wb + w * (sum_k123 - sum_b2 * R(0.5)));
        }
    }

    R norm = R(16) * pi * pi;
    return {c_m1 / norm, c_0 / norm, R(0)};
}

// ==================== Method C (ALT 2): Cutkosky On-Shell t-tbar Discontinuity for Exact 2Im ====================
template <typename R>
struct CutkoskyResult {
    R Im_J_m1; // Imaginary part of 2 * phase * I_box|_{eps^-1}
    R Im_J_0;  // Imaginary part of 2 * phase * I_box|_{eps^0}
    R min_neg_D2; // Diagnostic: min(-D2) on the 2-sphere (must be > 0!)
};

template <typename R>
CutkoskyResult<R> integrate_3t1g_cutkosky(
    const Vec4<R>& p3, const Vec4<R>& p4, const Vec4<R>& r2,
    R mt2, R s_tt, R c24, R mu2, const Poly3<R>& poly,
    int n_y, int n_phi
) {
    // Remember: phase = +i, and S(l) is purely imaginary, so f(l) = Re(phase * S(l)) = -Im(S(l)) is PURELY REAL!
    // Im(2 * phase * I_box) = 2 * Im_box_of_f
    // Let's boost to P = p3 + p4 CM frame:
    // For any 4-vector v, boost to rest frame of P = (E, vec_P) with M = sqrt(s_tt):
    //   v0' = (E * v0 - vec_P . vec_v) / M
    //   vec_v' = vec_v + [ (vec_P . vec_v)/(M*(E+M)) - v0/M ] * vec_P
    // Inverse boost (from CM back to lab) simply flips sign of vec_P!
    const R pi = Traits<R>::pi();
    const R ge = Traits<R>::gamma_e();
    Vec4<R> P = vadd(p3, p4);
    R M = Traits<R>::rsqrt(s_tt);
    R E = P[0];
    R beta_tt = Traits<R>::rsqrt(R(1) - R(4) * mt2 / s_tt);
    R pstar = R(0.5) * M * beta_tt;
    R pstar2 = pstar * pstar;

    auto boost_to_cm = [&](const Vec4<R>& v) -> Vec4<R> {
        R pv = P[1] * v[1] + P[2] * v[2] + P[3] * v[3];
        R c = pv / (M * (E + M)) - v[0] / M;
        return {(E * v[0] - pv) / M, v[1] + c * P[1], v[2] + c * P[2], v[3] + c * P[3]};
    };
    auto boost_to_lab = [&](const Vec4<R>& v) -> Vec4<R> {
        R pv = P[1] * v[1] + P[2] * v[2] + P[3] * v[3];
        R c = pv / (M * (E + M)) + v[0] / M;
        return {(E * v[0] + pv) / M, v[1] + c * P[1], v[2] + c * P[2], v[3] + c * P[3]};
    };

    Vec4<R> p3_cm = boost_to_cm(p3);
    R p3n = Traits<R>::rsqrt(p3_cm[1] * p3_cm[1] + p3_cm[2] * p3_cm[2] + p3_cm[3] * p3_cm[3]);
    R ez[3] = {p3_cm[1] / p3n, p3_cm[2] / p3n, p3_cm[3] / p3n};
    // Construct orthonormal triad (ex, ey, ez)
    R tmp[3] = {R(0), R(0), R(0)};
    if (Traits<R>::rabs(ez[0]) < R(0.9)) tmp[0] = R(1); else tmp[1] = R(1);
    R dot_t = tmp[0] * ez[0] + tmp[1] * ez[1] + tmp[2] * ez[2];
    R ex[3] = {tmp[0] - dot_t * ez[0], tmp[1] - dot_t * ez[1], tmp[2] - dot_t * ez[2]};
    R exn = Traits<R>::rsqrt(ex[0] * ex[0] + ex[1] * ex[1] + ex[2] * ex[2]);
    ex[0] /= exn; ex[1] /= exn; ex[2] /= exn;
    R ey[3] = {ez[1] * ex[2] - ez[2] * ex[1], ez[2] * ex[0] - ez[0] * ex[2], ez[0] * ex[1] - ez[1] * ex[0]};

    auto eval_f = [&](const Vec4<R>& l) -> R {
        Cpx<R> S = poly.c0;
        for (int a = 0; a < 4; ++a) {
            S += poly.c1[a] * l[a];
            for (int b = 0; b < 4; ++b) {
                S += poly.c2[a][b] * (l[a] * l[b]);
                for (int c = 0; c < 4; ++c) S += poly.c3[a][b][c] * (l[a] * l[b] * l[c]);
            }
        }
        // phase = +i => Re(phase * S) = -S.im
        return -S.im;
    };

    R f0 = -poly.c0.im;
    (void)c24;
    R D2_0 = mdot(r2, r2) - mt2;
    R g0 = f0 / D2_0; // Exact D2(0) = r2^2 - mt2 (equals -c24 up to fixture momentum-conservation/on-shellness defect!)

    std::vector<R> xy, wy;
    gl01(n_y, xy, wy);
    std::vector<R> cphi(n_phi), sphi(n_phi);
    for (int ip = 0; ip < n_phi; ++ip) {
        R phi = (R(2) * pi * R(ip)) / R(n_phi);
        cphi[ip] = Traits<R>::rcos(phi);
        sphi[ip] = Traits<R>::rsin(phi);
    }

    R int_sub = R(0);
    R min_neg_D2 = R(1e30);
    for (int iy = 0; iy < n_y; ++iy) {
        R y = xy[iy];
        R sin_th = R(2) * Traits<R>::rsqrt(y * (R(1) - y));
        R dz_coeff = -R(2) * y;
        R g_y = R(0);
        for (int ip = 0; ip < n_phi; ++ip) {
            R cp = cphi[ip], sp = sphi[ip];
            // l_cm = q1_cm - p3_cm = (0, pstar * (dz_coeff * ez + sin_th * (cp*ex + sp*ey)))
            Vec4<R> l_cm = {
                R(0),
                pstar * (dz_coeff * ez[0] + sin_th * (cp * ex[0] + sp * ey[0])),
                pstar * (dz_coeff * ez[1] + sin_th * (cp * ex[1] + sp * ey[1])),
                pstar * (dz_coeff * ez[2] + sin_th * (cp * ex[2] + sp * ey[2]))
            };
            Vec4<R> l_lab = boost_to_lab(l_cm);
            Vec4<R> lr2 = vadd(l_lab, r2);
            R D2 = mdot(lr2, lr2) - mt2;
            min_neg_D2 = std::min(min_neg_D2, -D2);
            g_y += eval_f(l_lab) / D2;
        }
        g_y /= R(n_phi);
        int_sub += wy[iy] * (g_y - g0) / y;
    }

    // Exact Cutkosky formula for Im(2 * phase * I_box):
    //   pref = 2 * (1/(16*pi^2)) * (-pi * beta_tt / (4 * pstar^2)) = -beta_tt / (32 * pi * pstar^2)
    //   Im_J_m1 = pref * (-g0) = -2 * pi / (16*pi^2 * s_tt * beta_tt) * (f0 / c24)
    //   Im_J_0  = pref * ( -(ln(mu^2 / (4*pstar^2)) - gamma_E) * g0 + int_0^1 (g(y)-g(0))/y dy )
    R pref = -beta_tt / (R(32) * pi * pstar2);
    R Im_J_m1 = pref * (-g0);
    R Im_J_0  = pref * (-(Traits<R>::rlog(mu2 / (R(4) * pstar2)) - ge) * g0 + int_sub);
    return {Im_J_m1, Im_J_0, min_neg_D2};
}

// ==================== CLI Driver ====================
// Reads a simple line-based task specification from stdin (produced by our Python orchestrator)
// and emits JSON lines to stdout!
// Format of input on stdin:
//   prec (64 | 80 | 128)
//   p1[0..3]
//   p2[0..3]
//   p3[0..3]
//   p4[0..3]
//   p5[0..3]
//   mt mh mu2
//   r1_ref[0..3]
//   r2_ref[0..3]
//   placement (1|2) ord (1|2) evanescent (0|1)
//   method (B | A | C | TRI)
//   n1 n2 eta_w_scale eta_u alpha1 tsplit_mult i0_sign

template <typename R>
void run_task(std::istream& in) {
    auto read_vec = [&]() -> Vec4<R> {
        Vec4<R> v;
        std::string s;
        for (int i = 0; i < 4; ++i) { in >> s; v[i] = Traits<R>::parse(s.c_str()); }
        return v;
    };
    auto read_real = [&]() -> R {
        std::string s; in >> s; return Traits<R>::parse(s.c_str());
    };

    Vec4<R> p1 = read_vec(), p2 = read_vec(), p3 = read_vec(), p4 = read_vec(), p5 = read_vec();
    R mt = read_real(), mh = read_real(), mu2 = read_real();
    Vec4<R> r1_ref = read_vec(), r2_ref = read_vec();
    int placement, ord, evan, n1, n2, i0_sign;
    std::string method;
    in >> placement >> ord >> evan >> method >> n1 >> n2;
    R eta_w_scale = read_real(), eta_u = read_real(), alpha1 = read_real(), tsplit_mult = read_real();
    in >> i0_sign;

    auto t0 = std::chrono::steady_clock::now();

    Vec4<R> pa = (placement == 1) ? p1 : p2;
    Vec4<R> q = vsub(pa, p5);
    R q2 = mdot(q, q);
    R mt2 = mt * mt, mh2 = mh * mh;

    ClosedTriResult<R> tri = eval_closed_top_triangle<R>(mh2, q2, mt2, mu2, (method == "TRI") ? n1 : 80);

    if (method == "TRI") {
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        std::cout << "{"
            << "\"prec\":\"" << Traits<R>::name() << "\","
            << "\"method\":\"TRI\","
            << "\"F0\":\"" << Traits<R>::fmt(tri.F[0]) << "\","
            << "\"F1\":\"" << Traits<R>::fmt(tri.F[1]) << "\","
            << "\"F2\":\"" << Traits<R>::fmt(tri.F[2]) << "\","
            << "\"max_ward_resid\":\"" << Traits<R>::fmt(tri.max_ward_resid) << "\","
            << "\"furry_max_diff\":\"" << Traits<R>::fmt(tri.furry_max_diff) << "\","
            << "\"wall_ms\":" << ms
            << "}\n";
        return;
    }

    Vec4<R> r1, r2, r3;
    R s_tt, c24, neg_pv1, neg_pv2;
    Poly3<R> poly = build_3t1g_poly_exact<R>(
        p1, p2, p3, p4, p5, mt, r1_ref, r2_ref, placement, ord, (evan != 0),
        r1, r2, r3, s_tt, c24, neg_pv1, neg_pv2
    );

    if (method == "C") {
        CutkoskyResult<R> cr = integrate_3t1g_cutkosky<R>(p3, p4, r2, mt2, s_tt, c24, mu2, poly, n1, n2);
        R M_m1_im = tri.F[0] * cr.Im_J_m1;
        R M_0_im  = tri.F[0] * cr.Im_J_0 + tri.F[1] * cr.Im_J_m1;
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        std::cout << "{"
            << "\"prec\":\"" << Traits<R>::name() << "\","
            << "\"method\":\"C_cutkosky\","
            << "\"Im_J_m1\":\"" << Traits<R>::fmt(cr.Im_J_m1) << "\","
            << "\"Im_J_0\":\"" << Traits<R>::fmt(cr.Im_J_0) << "\","
            << "\"M_m1_2Im\":\"" << Traits<R>::fmt(M_m1_im) << "\","
            << "\"M_0_2Im\":\"" << Traits<R>::fmt(M_0_im) << "\","
            << "\"min_neg_D2\":\"" << Traits<R>::fmt(cr.min_neg_D2) << "\","
            << "\"poly_self_check_rel\":\"" << Traits<R>::fmt(poly.poly_self_check_rel) << "\","
            << "\"born_ward_rel\":\"" << Traits<R>::fmt(poly.born_ward_rel) << "\","
            << "\"wall_ms\":" << ms
            << "}\n";
        return;
    }

    BoxResult<R> br;
    if (method == "B") {
        br = integrate_3t1g_methodB<R>(mt2, s_tt, c24, neg_pv1, neg_pv2, mu2, poly, r1, r2, r3,
                                       n1, n2, eta_w_scale, eta_u, alpha1, tsplit_mult, i0_sign);
    } else if (method == "A") {
        br = integrate_3t1g_methodA<R>(mt2, s_tt, c24, neg_pv1, neg_pv2, mu2, poly, r1, r2, r3,
                                       n1, n2, eta_u, i0_sign);
    } else {
        throw std::runtime_error("Unknown method: " + method);
    }

    // J = 2 * (+i) * I_box (for evanescent_hv: multiply by (-2 eps), so report J directly and let caller inspect!)
    Cpx<R> phase2(R(0), R(2));
    Cpx<R> J_m1 = phase2 * br.I_m1;
    Cpx<R> J_0  = phase2 * br.I_0;
    Cpx<R> M_m1 = J_m1 * tri.F[0];
    Cpx<R> M_0  = J_0 * tri.F[0] + J_m1 * tri.F[1];
    Cpx<R> F0_J0 = J_0 * tri.F[0];
    Cpx<R> F1_Jm1 = J_m1 * tri.F[1];

    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    std::cout << "{"
        << "\"prec\":\"" << Traits<R>::name() << "\","
        << "\"method\":\"" << method << "\","
        << "\"F0\":\"" << Traits<R>::fmt(tri.F[0]) << "\","
        << "\"F1\":\"" << Traits<R>::fmt(tri.F[1]) << "\","
        << "\"tri_ward_resid\":\"" << Traits<R>::fmt(tri.max_ward_resid) << "\","
        << "\"tri_furry_diff\":\"" << Traits<R>::fmt(tri.furry_max_diff) << "\","
        << "\"J_m1\":[\"" << Traits<R>::fmt(J_m1.re) << "\",\"" << Traits<R>::fmt(J_m1.im) << "\"],"
        << "\"J_0\":[\"" << Traits<R>::fmt(J_0.re) << "\",\"" << Traits<R>::fmt(J_0.im) << "\"],"
        << "\"F0_J0\":[\"" << Traits<R>::fmt(F0_J0.re) << "\",\"" << Traits<R>::fmt(F0_J0.im) << "\"],"
        << "\"F1_Jm1\":[\"" << Traits<R>::fmt(F1_Jm1.re) << "\",\"" << Traits<R>::fmt(F1_Jm1.im) << "\"],"
        << "\"M_m1\":[\"" << Traits<R>::fmt(M_m1.re) << "\",\"" << Traits<R>::fmt(M_m1.im) << "\"],"
        << "\"M_0\":[\"" << Traits<R>::fmt(M_0.re) << "\",\"" << Traits<R>::fmt(M_0.im) << "\"],"
        << "\"poly_self_check_rel\":\"" << Traits<R>::fmt(poly.poly_self_check_rel) << "\","
        << "\"born_ward_rel\":\"" << Traits<R>::fmt(poly.born_ward_rel) << "\","
        << "\"corner_cauchy_rel\":\"" << Traits<R>::fmt(br.diag_corner_cauchy_rel) << "\","
        << "\"wall_ms\":" << ms
        << "}\n";
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int prec;
    while (std::cin >> prec) {
        if (prec == 64) run_task<double>(std::cin);
        else if (prec == 80) run_task<long double>(std::cin);
        else if (prec == 128) run_task<__float128>(std::cin);
        else { std::cerr << "Invalid precision: " << prec << "\n"; return 1; }
    }
    return 0;
}
