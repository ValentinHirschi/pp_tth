<!-- redacted copy (sha256 of the original: 8522457848e5c20ed45c858b9a993a26b5beac2f3e47323b103b131debcf30dc); redaction rule: a path under a private file-system root -> '<private path>' | the producer's private working directory name -> '<producer directory>'; the reviewer's -> '<review directory>'; any other directory of the campaign's private checks tree -> '<private directory>'; the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the reviewer's two-letter account label -> 'reviewer' ('account <label>' -> 'independent account'; lower-case forms in names: '<label>-review/' -> 'independent-review/', '<label>long' -> 'revlong', '<label>-wp3...' build-cache names -> '<private path>'); any other account label -> 'another account' | the at-sign -> ' at ' -->

# Pre-registration: independent review of the longitudinal and total parts of D0431 / D0432 [gg-two_loop_born-1]

Reviewer: Claude Opus 5.5, fresh context, independent account (review sub-agent), 2026-12-11.
Written before any number of `out/wp3_stage1_D0431_D0432.json` was read (only its key layout was listed with all numbers masked),
and before any number of the Ward-target public values (D0443, D0444, D0449, D0450 in `nl0-bubble-insertions-massive-hosts`
and `gg-light-bubble-three-point26/fixtures/values.json.gz`) or of the released D0431/D0432 metric fixtures was read.

## 0. Exposure disclosure (things already seen before this file was written)

- E1. Producer milestone `milestones/bubble-wp3-massive-boxes-stage1.json`, item `unmet_or_failed_first[1].ward_longitudinal`:
  for D0431 and D0432 at archived500, orders -2..1, the producer's "direct" long value and its "-Vg^L" value were printed to
  my terminal (chart/component not labelled there; probably raw_mu2=1, full colour). I did not copy them anywhere and will not use them.
- E2. Public `gg-light-bubble-three-point26/README.md` table (eps^0, raw, mu = m_t, archived500, full colour) incl. the long eps^0
  of D0443 and D0449. Not used for tuning.
- E3. Prior review text (`bubble-wp3-massive-boxes-stage1-independent.json`) incl. its colour statement (D0431/D0432: c_AB i/6, c_BA -i/6, c_d 0).
- Nothing else. No producer code, binary or package in `<producer directory>/` will be run or imported.

## 1. Physics route (independent of the producer's route A box integration)

Dressed light-quark gluon (raw chart, per flavour, nl0 README normalisation, re-derived from Peskin's fermion-loop Pi):
D_{mu nu}(k) = i T_F G(eps) [c_g g_{mu nu}/(-k^2)^{1+eps} + c_L k_mu k_nu/(-k^2)^{2+eps}] (mu^2)^eps/(16 pi^2),
G = Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps), c_g = c_L = -2(D-2)/(D-1), D = 4-2eps.

Longitudinal part of the soft s-channel boxes (dressed gluon between the external t and tbar legs, host legs
D0431: [-ptb,-pH,p1+p2,-pt] (H on the antitop side), D0432: [-pt,-pH,p1+p2,-ptb] (H on the top side)):
contracting k_mu at the top end with ubar(pt) and k_nu at the antitop end with v(ptb) (Dirac equation only, exact in D dims)
removes the two outer top propagators exactly (factor +1 each, incl. vertex i's). Result (exact identity, no scaleless remainder):

  long(Dx) = Born s-channel diagram with the inner top propagator S(Q) replaced by
             i T_F G c_L (mu^2)^{2eps}/(16 pi^2)^2 J(Q),   and colour T^c -> T^b T^c T^b = -T^c/6,
  J(Q) = int d^Dk/(i pi^{D/2}) (Qslash - kslash + m)/[(-k^2)^{2+eps} (m^2-(Q-k)^2)]
       = Gamma(1+2eps)/Gamma(2+eps) int_0^1 dx x^{1+eps}(1-x)^{-1-2eps}(m^2 - x Q^2 - i0)^{-1-2eps} (x Qslash + m),
  Q = pt+pH (D0432), Q = -(ptb+pH) (D0431, fermion-flow momentum as in public kin.py `chain`).

Same derivation gives for the light-quark top self energy on the same propagator SE^L = (C_F colour) x same replacement,
hence the exact Ward relations box^L = -SE^L/8 = -Vg^L (partners D0431<->D0449<->D0450, D0432<->D0443<->D0444).

Numerics (Rust, std only, own crate in this directory; no TIRust/NinjaRS needed because the reduced integral is a closed
one-dimensional representation):
- x integral on the deformed path x = t + i lam t(1-t) (Im(m^2 - x Q^2) <= 0 everywhere, -i0 branch kept analytically, arg -> -pi at x=1),
  endpoint subtraction of (1-t)^{-1-2eps} at t=1, tanh-sinh quadrature with exact complements.
- Laurent coefficients eps^-3..eps^1 from a Cauchy circle in eps (N nodes, radius r) applied to the whole product.
- Born / interference: own Dirac (chiral rep.) and SU(3) colour, 16 helicities, gluon vectors with opposite-beam reference
  (implemented as transverse vectors with zero time component in the partonic CM frame, which is the public kin.py `helicity` basis),
  B = -i(sum of diagrams), M = -i(diagram) (public conventions, kin.py docstring: qqg i gamma T, ttH -i, ggg f V, props Peskin).
- Colour components: Born = c_AB b_AB + c_BA b_BA (f^{abc}T^c = -i(c_AB - c_BA)); component_k = gamma_k 2 sum_hel sum_j b_j^* C_jk K,
  C = [[16/3,-2/3],[-2/3,16/3]], gamma_AB = +i/6, gamma_BA = -i/6, c_d = 0 identically; full = c_AB + c_BA.
- Charts: value(chart) = exp(l eps) raw_mu2=1, l = 2 ln(mt^2) [raw_mu=mt], 2 gamma_E [exp_mu2=1], 2 ln mt^2 + 2 gamma_E [exp_mu=mt].
- Events: public `benchmarks/qqbar-bridge-partners/fixtures/{archived-point,authors1tev-point}.json` (momenta order p1,p2,pt,ptb,pH; mt, mH as given).

Internal uncertainty u_R per entry: 2 x max over variants {lam = 0.35, 0.7; tanh-sinh level h, h/2; circle (N=48, r=0.2), (N=64, r=0.3)}
of |variant - central| plus 1e-14 x S_R (S_R = largest |coefficient| eps^-2..eps^1 of the same series).

## 2. Pre-freeze controls (must pass before the freeze; bugs may be fixed only in this phase, each fix logged)

- K1 Born: sum_hel sum_col |B|^2 equals the public Born reference of `two-loop-complete-mixed-gg.json` (archived; authors) to rel 1e-10
  (normalisation conventions of averaging, if any, are recorded; an exact rational factor discrepancy is a convention, logged).
- K2 gauge: replacing e1 -> p1 (and e2 -> p2) makes the colour-ordered Born vanish to |.| <= 1e-10 x typical |b|.
- K3 J unit tests: (a) Q^2 = 0: J0 = m^{-2-4eps} B(2+eps,-2eps) analytically, rel <= 1e-12; (b) Euclidean Q^2 < m^2: lam = 0 vs lam = 0.5, rel <= 1e-12;
  (c) eps^-3 coefficient of every target is 0 to <= 1e-13 S.
- K4 calibration on UNRELATED public graphs (not Ward targets): light-quark top self energies D1065, D1066, D1071, D1078
  (nl0 package `fixtures/evaluations.json`, partners, `SE2F1` and `E2_central`, full colour, raw mu2=1, metric and long, both events),
  diagram identified from the plan's `tree` field (D1065: order H,g1,g2 SE at position 1; D1066: g1,H,g2 pos 0; D1071: g1,H,g2 pos 1;
  D1078: H,g2,g1 pos 1). PASS if |mine - public| <= 1e-9 x S for every order eps^-2..eps^1, both parts, both events.
  Metric SE uses K^M(Q) = Gamma(2eps)/Gamma(1+eps) int x^eps (1-x)^{-2eps}(m^2-xQ^2-i0)^{-2eps}[-(D-2) x Qslash + D m] and insertion
  S(Q) [-i T_F G c_g (mu^2)^{2eps}/(16pi^2)^2 C_F K^M] S(Q).
  If K4 fails I may debug conventions only on these four graphs, never on D0443/D0444/D0449/D0450 or producer values.

## 3. Blind freeze

After K1-K4, write `blind/mine_long_frozen.json` (D0431, D0432 x archived500, authors1tev x 4 charts x c_AB, c_BA, c_d, full x eps^-3..eps^1,
[re, im, u_R]) and record its sha256 + UTC in `blind/FREEZE.txt` before opening the producer file values, the released
D0431/D0432 metric fixtures, or the Ward-target public values. No change to the frozen file afterwards (post-freeze diagnostics go to evidence/ with a new name).

## 4. Comparisons and pass/fail criteria (entry = graph, event, chart, component, part, order)

d = |P - R| (complex modulus of [re, im] difference); S = max(S_P, S_R) per series (eps^-2..eps^1); a_P = producer allowance_internal.

- C1 long, producer vs my blind values, all 160 entries:
  AGREE if d <= 1e-9 S (orders eps^-3..eps^0) or d <= 1e-8 S (eps^1); FAIL if d > 1e-6 S (eps^-3..eps^0) or > 1e-5 S (eps^1); else MARGINAL.
  WITHIN_ALLOWANCE flag: d <= a_P + u_R. c_d entries: producer must be exactly 0 (re = im = 0), mine is 0 by construction.
- C2 Ward: (a) mine vs -Vg^L and vs -SE^L/8 from the public nl0 partner rows (raw mu2=1, full colour, both events) and vs -Vg^L of the
  public BUB54 table (archived500, all 4 charts, full colour); (b) the same for the producer's long. PASS if d <= max(1e-9 S, stated public delta)
  for eps^-2..eps^0 and <= max(1e-8 S, stated delta) at eps^1. The 1 TeV Ward targets are public but the D0443/D0449 1 TeV rows are not independently
  reviewed (nl0 README); recorded as such.
- C3 metric + long = total: (a) producer file per entry |m + l - t| <= 4 ulp(max(|m|,|l|,|t|)) (re and im separately);
  (b) producer metric == released metric on origin/main (bitwise or <= 1 ulp), incl. the 80 exact colour-zero c_d entries (long and total c_d must be exact 0 too);
  (c) total_P vs (released metric + my long): d <= A_metric_released + u_R + 1e-9 S.
- C4 allowance audit and supported allowance A per entry:
  raw: A_raw(n) = max(a_P,raw(n), d_raw(n) + u_R,raw(n)); other chart c: A_c(n) = max(a_P,c(n), d_c(n) + u_R,c(n), sum_{k>=0} |l_c|^k/k! A_raw(n-k)).
  total: A^tot_c(n) = max(a_P^tot, A^metric_released_c(n) + A^long_c(n), d^tot_c + u_R, transport of A^tot_raw).
  Also the producer's own criterion 4: a_P,c(n) >= sum_k |l_c|^k/k! a_P,raw(n-k) (tolerance 1e-9 rel); every violation counted with factor.
  Exact colour zeros keep A = 0.
- Negative controls (must each produce FAIL with d/(tolerance) >= 1e3 for at least one eps^-2..eps^0 entry, and the verifier must not report AGREE overall):
  N1 flipped sign of my long; N2 wrong vertex/geometry (D0431 evaluated with Q = pt+pH, i.e. Higgs on the wrong side); N3 mismatched chart
  (my raw_mu2=1 compared with producer exp_mu=mt); N4 wrong colour (gamma_AB = -i/6, gamma_BA = +i/6).

## 5. Verdict rules (per graph)

- release: every long and total entry eps^-3..eps^0 AGREE (eps^1 AGREE or MARGINAL), C2 PASS at both events, C3 exact, and a_P >= A on every entry incl. criterion 4.
- release-after-allowance-fix: as release, but some a_P < A (understated allowance); release condition = restate allowance to >= A (table given).
- release-with-label: eps^-3..eps^0 AGREE but eps^1 not AGREE, or a Ward target unavailable/unreviewed at one event; label stated.
- withhold: any FAIL at eps^-3..eps^0, C3 not exact, released-metric mismatch, or a negative control that does not fire.

## 6. Other checks

- Disambiguation: D0431/D0432 [gg-two_loop_born-1] vs [gg-two_loop_born-0] by (stable_id, cell) in plan/partners and origin/main dashboard.
- Partner status: n_l^0 partners (D0319/D0703 for D0431, D0320/D0704 for D0432) status on origin/main dashboard, and whether any package covers them.
- Privacy scan of the producer inputs I pin (values file, milestone, receipts) for absolute home/user paths, usernames, e-mails; my record must have 0 hits.
- Budget: <= 4.5 CPU-h, watchdog stop at 4.2 CPU-h (/proc of my process tree), taskset -c 0-7, no cluster, Rust only with CARGO_TARGET_DIR under <private path>
