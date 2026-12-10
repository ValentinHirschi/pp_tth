# QQ-NL1-CROSS8, all eight routes: protocol addendum
Written 2026-12-10 (host clock 07:45Z), BEFORE any production value of the six new graphs was computed.  The pilot
protocol (../protocol.md, amendments A1-A5) stays in force; the pilot's files are not modified (new code in eight/src,
pilot modules imported read-only).  Done before writing this: census/structure survey, colour of all eight
(runs/colour8.json), validation of the new closed form S3nu against the kernel (runs/test8.json, no graph value).

## Graphs (stable ids, census of the pilot)
| graph | id | light q->qbar | top t->tbar | box type | colour (T_F incl.) | C partner | soft type | longitudinal Ward |
|---|---|---|---|---|---|---|---|---|
| D113 | 8610e30e182b55f8ed8f05a5162604ab | g G | H G g | opposite | -1/3 | D120 | A | middle (pilot) |
| D114 | 251e2bf9346589b29b707169096d6701 | G g | H G g | same | 7/6 | D119 | A | middle |
| D115 | 989c7a7e6b33f3c889b86f241d3dee13 | g G | H g G | same | 7/6 | D122 | C | end |
| D116 | 961b5651e6daebd678e330b99b75dbf5 | G g | H g G | opposite | -1/3 | D121 | C | end |
| D119 | 24f674765cfae34027514723ac2c0d93 | g G | g G H | same | 7/6 | D114 | A | middle |
| D120 | be40f0e0a8ccd56a9ed0163aa0c4b611 | G g | g G H | opposite | -1/3 | D113 | A | middle (pilot) |
| D121 | d4b1d06260d1755039d2ee72b389b7bb | g G | G g H | opposite | -1/3 | D116 | C | start |
| D122 | 0de6c018fc47d6ae389c2dc6a7a33e45 | G g | G g H | same | 7/6 | D115 | C | start |
(full ids in ../runs/census.json; colour = T_F/16 (d.d -+ f.f), explicit SU(3) = symbolic = private colour.py.)
One-loop boxes shared by two routes (the other gluon dressed): {D113, D116}, {D120, D121}, {D114, D115}, {D119, D122}.

Soft type A: undressed gluon at an external top vertex (soft triangle S3, eps^-3 = pref b'_-1 N(0)/(-s)/(2a)), as pilot.
Soft type C (new): dressed gluon at an external top vertex.  Predictions (eight/src/poles8.py):
  S3nu = Gamma(1+2e)/Gamma(1+e) B(-4e,1+e) a^{-1-2e} (-1/(2e)) 2F1(1+2e,-2e;1-2e;1-m^2/a), a = 2 qB.qT (shifted to l = 0),
  Box_-2 = N(l=0)/A0 /(8a);  Box_-1 = [N(l=0;D)/A0 S3nu]_-1 - I_AB - (1/2) I_BC(soft-subtracted).
  Longitudinal of type C: the Ward identity cancels B (light) and T (top, external end): exactly one massless bubble
  (A, C^{2+eps}) with constant numerator; it has an eikonal soft pole: eps^-3 = 0 but eps^-2 NOT zero, predicted in
  closed form (Gamma functions) at all orders.  Type A: longitudinal eps^-3 = eps^-2 = 0 (pilot).

## Frozen settings (pilot)
Route A: lam 8, quintic map, K = 24, rho = 0.1, central n = 80; allowance variants n = 64, K = 32/rho 0.12, lam 5; ladder n = 48.
Route B (metric, fixed eps): decomposition 'last', unsubtracted, lam 5, quintic(u^5), n = 128/160, eps in {-0.10,-0.15,-0.20,
-0.25,-0.15+-0.05i}.  RB-long: route W at lam 4, n 96 vs direct unreduced (unsubtracted, 'last', lam 5, u^8, n 96) at
eps in {-0.70-0.10i, -0.75+0.10i, -0.80, -1.20+0.05i}.  (These are the pilot's final, passing settings.)

## Checks and thresholds (pilot thresholds kept)
| id | check | threshold |
|---|---|---|
| C1 | colour explicit vs symbolic vs private | exact |
| P3 | metric eps^-3 vs soft prediction (type A: S3; type C: S3nu) | rel 1e-8 |
| P2 | metric eps^-2 vs soft + collinear prediction | rel 1e-6 |
| PL | type A: long eps^-3, eps^-2 zero; type C: long eps^-3 zero, eps^-2 vs closed-form eikonal bubble | zero: |c| <= 1e-8 x |metric c_-2|; type C eps^-2: rel 1e-6 |
| RW | Ward bubble piece by the kernel vs closed Gamma form | abs <= 1e-7 x max_n |c_n| |
| RB | route A vs route B (metric, 6 eps) | rel 1e-6 |
| RBL | route W vs direct unreduced longitudinal integrand (4 eps) | rel 1e-6 |
| M | integer-power box vs MadLoop per diagram (2Re, 2Im, eps^-2..eps^0, both events) | abs <= 1e-7 x max_k |ML_k| |
| SB | integer-power boxes of the two routes sharing a one-loop box (same physics, different line labelling/sectors), n 80 | rel 1e-7 per order |
| CC | pair members at equal grid n = 80 (one member at C(E)), all parts, orders with nonzero values | rel 1e-8 |
| L2 | Laurent-level second route (below) vs route A, metric, eps^-3..eps^1 | rel 1e-6 of |c_n| (complex modulus) |
| CV | internal allowance (as pilot) | reported, not a check |

## Second Laurent route L (task 2)
Per-point ANALYTIC eps-expansion of the subtracted sector integrand: every factor (Gamma prefactor, t^(A+B eps),
U^(..eps), F^(..eps), integrated subtraction 1/(A+1+B eps), (D-4)-polynomial numerator) is expanded in eps at each
quadrature point (exp(eps X) = sum (eps X)^k/k!, products truncated), and the Laurent coefficients are integrated
directly: no eps circle, no Cauchy extraction, no K/rho.  Also different: decomposition order 'last', lam 4, node map
quintic(u^2), grid n = 64 and 80 (their difference reported as route-L allowance).  Shared with route A: numerator
tables, U/F construction, decomposition algorithm, subtraction formula and deformation formula (stated as
not independent).  Graphs: at least D113 (type A) and D115 (type C), both events; more if cost allows (decided by cost,
not by results).  Validation first on closed forms (soft triangle S3, S3nu, bubble).

## Task 3 (convergence statement)
Integer-power part of D120 at authors1tev at n = 64, 80, 96, 112 (route A, frozen settings otherwise); the n-dependence
of each order is reported and used to explain the pilot's 2.0e-8 cross-grid miss (no threshold).

## Task 4
Signed eight-graph sum (colour included) per part (metric, long, total), event, scale and measure, with linearly added
allowances, labelled as a gauge-dependent subset: no counterterms, not a channel total, not gauge invariant.
The longitudinal sum's poles are reported, and which graph classes they must pair with.

## Negative controls (must fail the named check)
conjugated i0 in the prediction (P2, type C); collinear coefficient 1 (P2, type C); dropped integrated subtraction (P3, type C);
undressed soft triangle (power 1) used for type C (P3); top Ward sign flipped (RBL, type C); swapped light line (M);
wrong colour d.d+f.f (C1, pilot); route L with the exp series truncated at first order (L2).

## Limits
At most two single-thread workers, under 8 GB; python -B; no deletions; own PIDs only; no Slurm, commits, pushes, posts.
