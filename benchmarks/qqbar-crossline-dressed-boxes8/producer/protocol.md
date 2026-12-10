# QQ-NL1-CROSS8 pilot: protocol (written 2026-12-09 ~23:05Z, before any graph value was computed)

Scope: the charge-conjugation pair D113 (8610e30e182b55f8ed8f05a5162604ab) and its partner (identified by
code in census.py), bare 2<B|M_G> per light flavour, HV, Feynman gauge, eps^-3..eps^1, events archived500
(m_t = 173.3) and authors1tev (m_t = 175), mu^2 = 1 GeV^2 and mu = m_t, raw and exp measures, metric (g_mn)
and longitudinal (k_m k_n) parts of the dressed gluon separately. Inputs: origin/main 930caa5 (identical to
51ca579 for every input path; census file identical to f2ffd52), extracted with git archive into ref/.

## Method fixed in advance
- Graph = colour x K x b'(eps) x Box_nu(eps); b'(eps) = c(D) G(eps)/(16 pi^2) (light bubble, T_F in colour),
  Box_nu = one-loop box with the dressed line at power 1+eps (metric) or 2+eps (longitudinal).
- Route A (production): Feynman parameters, primary + iterated sector decomposition of F, endpoint
  subtraction with analytically integrated subtraction terms, contour deformation in sector variables,
  tensor-product Gauss quadrature, eps on a circle (K = 24, rho chosen below 1/4 of the nearest singularity),
  Laurent coefficients by discrete Cauchy.
- Route B (second integration route, metric and longitudinal): the UNSUBTRACTED box at fixed eps in the strip
  -1/2 < Re eps < 0 where it converges, with a different decomposition strategy, different deformation and
  different quadrature maps, compared with route A's function (not its truncated series) at the same eps.
- Route W (longitudinal only): Ward-identity reduction of the k_m k_n part to a triangle (A, C^{2+eps}, T)
  and a closed-form massless bubble; Laurent coefficients compared with route A.
- Integer-power control: bubble factor -> 1, power -> 1 gives the one-loop box. External check: MadLoop
  3.7.0 (d d~ > t t~ h [virt=QCD], UV couplings zeroed, R2 kept) with a loop filter that selects ONE loop
  diagram by its diagram id; ids identified from the loop-line and attached-structure sequence printed
  during generation (crossed box, Higgs outside the loop on the t or on the t~ side). The integer-power
  pentagons are thereby excluded per diagram. If per-diagram isolation fails, the control is redefined on the
  sum of the selected diagrams and said so.

## Acceptance checks and thresholds (fixed now)
| id | check | threshold |
|---|---|---|
| C1 | colour: own explicit SU(3) contraction and symbolic d.d / f.f decomposition vs colour.py | exact rational equality |
| P3 | metric eps^-3 per graph vs closed-form soft-collinear prediction N(0)/(-s) x 1/(2 * 2p1.p4) x b'_-1 | rel. 1e-8 (complex modulus) |
| P2 | metric eps^-2 per graph vs prediction (soft triangle closed form + collinear-p1 residue with coefficient 1 + collinear-p2 residue with coefficient 1/2, 1D integrals) | rel. 1e-6 of |c_-2| |
| PL | longitudinal eps^-3 and eps^-2 (predicted zero: Ward identity removes the quark line, soft dressed-line region suppressed) | |c| <= 1e-8 x |metric c_-2| |
| RB | route A function vs route B at eps in {-0.10, -0.15, -0.20, -0.25, -0.15+0.05i, -0.15-0.05i}, metric and longitudinal | rel. 1e-6 |
| RW | longitudinal Laurent coefficients eps^-1..eps^1, route A vs route W | abs <= 1e-7 x max_n |c_n| |
| M  | integer-power box per diagram vs MadLoop, 2Re and 2Im, eps^-2..eps^0, both events | abs <= 1e-7 x max_k |ML_k| |
| CC | D113 at event E vs partner at the charge-conjugated event C(E) (p1<->p2, p3<->p4), all orders | rel. 1e-8 |
| CV | internal convergence: grid ladder, contour variant, K=32 extraction | reported as allowance delta (not an independent uncertainty) |

Negative controls (must fail the named check, run and recorded): conjugated i0 (P2/M), wrong collinear-p2
coefficient 1 instead of 1/2 (P2), dropped integrated subtraction term (P3/P2), swapped light-line order
(M), wrong colour structure d.d + f.f (C1), longitudinal part with the quark propagator not cancelled (PL).

If a pole check fails the pilot stops and reports which step failed.

## Amendments (recorded during the computation; earlier text above is unchanged)
A1 (kernel settings, no threshold change). Contour-deformation strength lam 0.5 -> 8 and node map t = u^3 ->
   quintic t = 10u^3 - 15u^4 + 6u^5 (clusters at both ends). Reason: the released box D132 (kernel test T3)
   and the D113 eps^-2 coefficient converged slowly with u^3 (D113 eps^-2 vs prediction: 5e-4, 7e-5, 1e-5 at
   n = 48, 64, 80); with the quintic map 3.5e-7 at n = 48 and 6.5e-9 at n = 64. Decided BEFORE the production
   values were produced; the pole predictions were not changed.
A2 (longitudinal route). Earlier text: "RW: longitudinal Laurent coefficients eps^-1..eps^1, route A vs route W"
   and "RB ... metric and longitudinal" in the strip -1/2 < Re eps < 0.  Found: the direct longitudinal
   integrand has sector exponents t^(-2-2 eps) (power-like soft region l -> 0 with the light-quark propagator
   vanishing linearly); it converges only for -2 < Re eps < -1/2 and needs second-order subtraction, which the
   kernel does not implement.  Now: the longitudinal Laurent coefficients come from route W (the Ward-reduced
   pieces, triangle A,C^(2+eps),T and bubble A,C^(2+eps), through the same sector kernel).  RW is redefined as
   the kernel bubble piece vs its closed Gamma-function form (same threshold).  RB-long compares route W with
   the DIRECT unreduced integrand (unsubtracted, other decomposition, other map) at
   eps in {-0.70-0.10i, -0.75+0.10i, -0.80, -1.20+0.05i} (same threshold 1e-6).  Consequence, stated in the
   handoff: the longitudinal Laurent coefficients have one numerical route plus a function-level independent
   check of the reduction; the eps-expansion itself of the longitudinal part is not independently re-derived.
A3 (negative control). Earlier: "longitudinal part with the quark propagator not cancelled (PL)".  The
   uncancelled form cannot be Laurent-expanded with this kernel (A2).  Replaced by: "Ward partner (the term
   without the loop top propagator) omitted (PL)".
A4 (P2 wording). "collinear-p1 / collinear-p2" means: collinear to the light-quark line momentum qB of the box
   (coefficient 1) and the (B, C) dressed collinear line (coefficient 1/2); for the partner D120 the roles
   of p1 and p2 are exchanged.  Formulas unchanged.
A5 (CC grid). D113 at C(E) is run at n = 64 and compared with D120 at n = 80 (and n = 64, reported).
