# q qbar -> t tbar H, n_l^1: 87/87 IR pole closure and finite remainder H^(2,n_l^1) (archived 500 GeV event)

Package type `channel_closure_and_finite_remainder`. **new_graphs = 0**: all 87 graphs of cell
`qqbar-two_loop_born-1` were already public. Every graph is keyed by `(stable_id, cell)`. This package makes
one **precision upgrade** (D107, D108, D109, D110, already public in `benchmarks/qqbar-nl1-penta-bubbles` at
allowance-level precision near 1e-5) and closes the channel.

- channel: `q qbar -> t tbar H (n_l^1, 87/87 graphs)`
- event: `archived (sqrt(s) = 500 GeV, m_t = 173.3 GeV)` (m_H = 125 GeV; momenta in `fixtures/public-inputs.json`). No other event is released here.
- decision: **release-with-label** on all three items: (a) D107-D110, (b) X, (c) 87/87 closure and H^(2,n_l^1)
- quantity: 2<M0|M2> (Re, Im), bare, HV, Feynman gauge, g_s = y_t = 1, helicities and colours summed (unaveraged), per light flavour, (16 pi^2)^-2 included, GeV^-2
- charts: `raw|mu2=1GeV2`, `exp|mu2=1GeV2` (raw x exp(2 gamma_E eps)), `raw|mu=mt` (raw x (m_t^2)^(2 eps)), `exp|mu=mt`

Verify (standard library only; writes nothing; exit 0 = PASS):

```
python3 -B verify.py            # all checks + negative controls
python3 -B verify.py --json     # machine-readable report
```

## Not met, failed or disclosed (read first)

- Pole TARGET |residual| < 1e-7 x B/(16 pi^2)^2 is NOT met at eps^-1: producer worst 5.95e-7 (mu^2 = 1 GeV^2) and 6.44e-7 (mu = m_t); review worst 5.84e-7 and 6.33e-7. The HARD gate 1e-6 is met on 8/8 pole components at both scales by both the producer and the independent review. The residual is <= 0.005 sigma_lin and is set by the 83 public inputs (sigma_lin at eps^-1 is dominated by the released tolerance of the nonabelian-top-vertex-light-bubble family, benchmarks/qqbar-topside-three-gluon-six).
- D107-D110 own-precision STRETCH 1e-8 is NOT met: review precision <= 4.5e-8 relative per complex entry (<= 7.9e-10 of the order scale); producer mu = m_t charts at eps^0 1.4e-7 (raw) / 2.1e-7 (exp) relative to the cancellation-reduced coefficient itself (<= 1.2e-9 relative to the order scale). The 1e-7 target is met by the review.
- The producer's pre-coded two-route gate failed 3 of 144 D107-D110 entries; they pass only with a robust estimator chosen after seeing the data. The independent review (own engine) agrees with the producer on 128/128 entries within 0.26 x 3 sigma_comb, so the change is harmless, but it is disclosed.
- X STRETCH 1e-11 (relative to |X|) is NOT met: review vs producer 3.7e-11 (Re) / 2.0e-11 (Im); the hard tolerance 1e-8 is met.
- D107-D110 |Im eps^-3|: absolute criterion <= 1e-14 met (<= 2.8e-20 with colour, all charts); the relative wording (<= 1e-14 x |Re eps^-3|) is not met on D107, D108, D109 (1.4e-14 .. 1.4e-13), every value being zero within quadrature noise.
- sigma_lin of H is a LINEAR sum of heterogeneous public tolerances, bounds and modelled errors (the 11 top-current graphs carry no per-graph value; their package-level error model is used), not a 1-sigma uncertainty.
- Two public conventions are inferred, not stated, by their packages (the light-triangle Im phase rule and the exp measure of the n_l n_h 8-graph sum); both are confirmed by the pole closure (flipping the light-triangle Im leaves 17.1 x B/(16 pi^2)^2 at eps^-1; reading the n_l n_h sum as raw leaves 2.05 x).
- Producer and review share the 83 public inputs: their agreement tests D107-D110, X and the UV/IR assembly, not the 83 public values themselves.
- Changes made after seeing data are disclosed by both producer and review (colour normalisation of the first Part C run, gluon roles in the longitudinal numerator, exact Ward-reduced longitudinal form, contour deformation forms, X anchors taken from the public golden record, quadrature settings).
- An earlier closure record stated that X was not public; the public golden M1_gauge record carries eps^1 and agrees with the review's X within 3.7e-11 (golden error model 1.75e-10).

## Required public labels (verbatim)

**(a) D107-D110** (release-with-label): Independently reproduced by a fresh-context review with its own pure-Rust Feynman-parameter engine: all 128 compared entries (4 charts, eps^-4..eps^0, Re/Im) agree with the producer within 0.26 x 3 sigma_comb and with the earlier public package within 0.25 x 2 sigma_pub. Review precision <= 4.5e-8 relative per entry (<= 7.9e-10 of the order scale); the 1e-8 stretch is not met. The producer's own two-route gate failed 3/144 entries with its pre-coded estimator and passes only with a robust estimator chosen after seeing the data; the independent agreement shows this change is harmless.

**(b) X** (release-with-label): X = O(eps^1) of the non-fermionic one-loop 2<M0|M1>, exp measure, mu^2 = 1 GeV^2: independently reproduced to 3.7e-11 (Re) / 2.0e-11 (Im) relative to |X| (second setting <= 3.6e-10); agrees with the public golden M1_gauge eps^1 within 3.7e-11 (golden error model 1.75e-10). The 1e-11 stretch is not met. The OneLOop/CutTools, NinjaRS and TIRust library outputs used in this repository stop at eps^0 (or lower) for triangles, boxes and pentagons, so X comes from Feynman-parameter quadrature.

**(c) 87/87 closure and H^(2,n_l^1)** (release-with-label): Independent first-principles UV (MSbar alpha_s with n_l light flavours + decoupling, on-shell top mass/Yukawa/wave function) and Becher-Neubert IR closure: all 8 pole components (eps^-4..eps^-1, Re/Im) below 1e-6 x B/(16 pi^2)^2 at mu^2 = 1 GeV^2 and mu = m_t (worst 6.3e-7 at eps^-1; the 1e-7 target is not met at eps^-1, limited by the 83 public inputs and within 0.005 sigma_lin). H reproduced to <= 4e-14 absolute (<= 0.002 sigma_comb) at both scales; RG evolution from mu^2 = 1 GeV^2 to mu = m_t matches the direct result within 0.02 sigma. sigma_lin is a linear sum of heterogeneous public tolerances and bounds (dominated by the topside-six tolerance), not a 1-sigma uncertainty.

## Ledger (87/87)

79 pure-light graphs + 8 n_l n_h graphs (one published 8-graph sum, `benchmarks/two-loop-mixed-fermions.json`);
83 public inputs used unchanged + 4 precision upgrades (D107-D110); 0 new, 0 duplicates, 0 missing. The full
ledger (name, stable_id, cell, family, flavour, role, public source) is `results.json` `ledger`.

| precision upgrade | stable_id | cell | colour |
|---|---|---|---|
| D107 | e5f45ebef02eda123878b2865f85a8e5 | qqbar-two_loop_born-1 | 7/6 |
| D108 | 5fc4953de640d93c3a63d5e6da35d5b3 | qqbar-two_loop_born-1 | -1/3 |
| D109 | e5b7ba44f2f025620a19cae1719f3aed | qqbar-two_loop_born-1 | -1/3 |
| D110 | 78dbb31fe6c47400a8590f0c3b1b6547 | qqbar-two_loop_born-1 | 7/6 |

## (a) D107-D110 precision upgrade

All four charts (raw and exp, mu^2 = 1 GeV^2 and mu = m_t), eps^-4..eps^0, with the producer 1 sigma, the producer
second route, the review value and the review sigma are in `results.json` `D107_D110`. eps^-4 = 0 exactly.
Review agreement: 128/128 compared entries within 0.26 x 3 sigma_comb (worst 0.2556);
96/96 colour-stripped entries agree with the earlier public values within 0.25 x 2 sigma_pub. The closure uses
the producer chart values with a 3 sigma input uncertainty.

| graph | chart | order | Re | Im | sigma |
|---|---|---|---|---|---|
| D107 | exp|mu2=1GeV2 | eps^-3 | +6.2185841871657e-08 | +1.4083773057673e-20 | 5.1e-20 |
| D107 | exp|mu2=1GeV2 | eps^-2 | -1.4271925381827e-06 | +5.3117303392771e-07 | 1.4e-16 |
| D107 | exp|mu2=1GeV2 | eps^-1 | +1.4837904391702e-05 | -1.1544518059522e-05 | 3.4e-15 |
| D107 | exp|mu2=1GeV2 | eps^0 | -9.1900396549030e-05 | +1.2280169633499e-04 | 4.0e-14 |
| D107 | exp|mu=mt | eps^-3 | +6.2185841871657e-08 | +1.4083773057673e-20 | 5.1e-20 |
| D107 | exp|mu=mt | eps^-2 | -1.4491446001511e-07 | +5.3117303392800e-07 | 1.4e-16 |
| D107 | exp|mu=mt | eps^-1 | -1.3705948393874e-06 | -5.9167868934577e-07 | 7.4e-16 |
| D107 | exp|mu=mt | eps^0 | +1.5140705387764e-06 | -2.3230794581968e-06 | 6.1e-15 |
| D108 | exp|mu2=1GeV2 | eps^-3 | +1.7767383391904e-08 | +7.8530676801248e-21 | 1.4e-20 |
| D108 | exp|mu2=1GeV2 | eps^-2 | -4.1491367695732e-07 | +1.4398806364477e-07 | 7.2e-18 |
| D108 | exp|mu2=1GeV2 | eps^-1 | +4.4496582666576e-06 | -3.1439387343569e-06 | 5.7e-16 |
| D108 | exp|mu2=1GeV2 | eps^0 | -2.9056267381910e-05 | +3.3932157525062e-05 | 3.3e-15 |
| D108 | exp|mu=mt | eps^-3 | +1.7767383391904e-08 | +7.8530676801248e-21 | 1.4e-20 |
| D108 | exp|mu=mt | eps^-2 | -4.8548511766547e-08 | +1.4398806364493e-07 | 7.3e-18 |
| D108 | exp|mu=mt | eps^-1 | -3.2865932761647e-07 | -1.7489092584370e-07 | 5.6e-16 |
| D108 | exp|mu=mt | eps^0 | +4.5024650149045e-07 | -2.8513688120645e-07 | 1.3e-14 |
| D109 | exp|mu2=1GeV2 | eps^-3 | +1.6847700205048e-08 | +4.3313611941297e-21 | 1.1e-20 |
| D109 | exp|mu2=1GeV2 | eps^-2 | -3.8838460837927e-07 | +1.4127983930373e-07 | 1.2e-16 |
| D109 | exp|mu2=1GeV2 | eps^-1 | +4.0855838489306e-06 | -3.0574222407526e-06 | 3.0e-15 |
| D109 | exp|mu2=1GeV2 | eps^0 | -2.5929823029240e-05 | +3.2523411578511e-05 | 3.7e-14 |
| D109 | exp|mu=mt | eps^-3 | +1.6847700205048e-08 | +4.3313611941297e-21 | 1.1e-20 |
| D109 | exp|mu=mt | eps^-2 | -4.0983399514729e-08 | +1.4127983930382e-07 | 1.2e-16 |
| D109 | exp|mu=mt | eps^-1 | -3.4122109105273e-07 | -1.4421828027297e-07 | 6.0e-16 |
| D109 | exp|mu=mt | eps^0 | +3.6549144021592e-07 | -4.8565713167368e-07 | 1.5e-15 |
| D110 | exp|mu2=1GeV2 | eps^-3 | +5.8966950717664e-08 | +2.8213598103314e-20 | 5.3e-20 |
| D110 | exp|mu2=1GeV2 | eps^-2 | -1.3864148972666e-06 | +4.9035770001691e-07 | 2.8e-17 |
| D110 | exp|mu2=1GeV2 | eps^-1 | +1.4901843507914e-05 | -1.0804811645095e-05 | 2.3e-14 |
| D110 | exp|mu2=1GeV2 | eps^0 | -9.6848546898580e-05 | +1.1734863871867e-04 | 9.8e-14 |
| D110 | exp|mu=mt | eps^-3 | +5.8966950717664e-08 | +2.8213598103314e-20 | 5.3e-20 |
| D110 | exp|mu=mt | eps^-2 | -1.7051066624082e-07 | +4.9035770001749e-07 | 2.8e-17 |
| D110 | exp|mu=mt | eps^-1 | -1.1501343968357e-06 | -6.9358841054580e-07 | 2.3e-14 |
| D110 | exp|mu=mt | eps^0 | +1.8498758451475e-06 | -1.2004223021845e-06 | 4.6e-13 |

## (b) X = O(eps^1) one-loop input

X = O(eps^1) coefficient of the non-fermionic one-loop bare HV interference 2<M0|M1> (21 Feynman-gauge gluon and ghost loop graphs, closed quark loops excluded), exp measure, mu^2 = 1 GeV^2, GeV^-2.

| source | X |
|---|---|
| producer route A (used) | +3.4334852366351e-02 +3.3934540859963e-03 i |
| producer route B | +3.4334852366350e-02 +3.3934540859965e-03 i |
| review setting A | +3.4334852367632e-02 +3.3934540866944e-03 i |
| review setting B' | +3.4334852378890e-02 +3.3934540882372e-03 i |
| public golden M1_gauge eps^1 | +3.4334852366352e-02 +3.3934540859957e-03 i (error model 1.750e-10) |

Review vs producer 3.7e-11 (Re) / 2.0e-11 (Im) relative; review vs the public golden eps^1 3.7e-11. Do the
libraries reach eps^1? no. The OneLOop/CutTools, NinjaRS and TIRust library outputs used in this repository stop at eps^0 (or lower) for triangles, boxes and pentagons (only tadpoles and bubbles carry positive orders), so X is obtained by Feynman-parameter quadrature (producer: two routes, bank masters and own projective quadrature; review: own engine, two settings). H^(2,n_l^1) depends on X affinely through the light alpha_s counterterm: dH = 2 (16 pi^2)^-1 z1l dX = (4/3)/(16 pi^2) dX; the poles do not depend on X.

## (c) UV renormalisation, IR pole closure and H^(2,n_l^1)

UV: MSbar alpha_s with n_l light flavours and zero-momentum top decoupling (n_h = 1); on-shell top mass, Yukawa (= mass) and top wave function, one loop and the two-loop n_l part, exact in eps. IR: Becher-Neubert (massive Catani) Z factor, minimal subtraction: H = eps^0 of [A2_ren - a L_ren Z1 P0 - a^2 Z2_nl P0], P0 = 2B, a = 1/(16 pi^2) (Becher-Neubert, the massive generalisation of Catani).
Hard gate: every pole component below 1e-6 x B/(16 pi^2)^2 = 6.2307e-14 GeV^-2.
8/8 pole components pass at both scales for the producer and the review. The target 1e-7 is not met at eps^-1.

| scale | order | comp | prediction (UV + IR) | producer residual | producer / (B/(16 pi^2)^2) | review / (B/(16 pi^2)^2) | producer / sigma_lin |
|---|---|---|---|---|---|---|---|
| mu2=1GeV2 | eps^-4 | re | 0.0000e+00 | -1.448e-22 | 2.323e-15 | 2.323e-15 | 3.690e-05 |
| mu2=1GeV2 | eps^-4 | im | 0.0000e+00 | -8.267e-23 | 1.327e-15 | 1.327e-15 | 2.437e-06 |
| mu2=1GeV2 | eps^-3 | re | -1.6615e-07 | 1.390e-18 | 2.230e-11 | 1.996e-11 | 1.177e-01 |
| mu2=1GeV2 | eps^-3 | im | 0.0000e+00 | -1.777e-18 | 2.851e-11 | 2.947e-11 | 1.289e-01 |
| mu2=1GeV2 | eps^-2 | re | -1.1900e-06 | -1.609e-16 | 2.582e-09 | 2.554e-09 | 5.060e-05 |
| mu2=1GeV2 | eps^-2 | im | 8.9378e-07 | -2.828e-16 | 4.539e-09 | 4.573e-09 | 8.419e-05 |
| mu2=1GeV2 | eps^-1 | re | 3.5260e-05 | -3.707e-14 | 5.950e-07 | 5.844e-07 | 4.779e-03 |
| mu2=1GeV2 | eps^-1 | im | -1.0486e-05 | 1.297e-14 | 2.081e-07 | 1.953e-07 | 1.380e-03 |
| mu=mt | eps^-4 | re | 0.0000e+00 | 1.385e-22 | 2.223e-15 | 2.223e-15 | 5.678e-04 |
| mu=mt | eps^-4 | im | 0.0000e+00 | 2.522e-22 | 4.048e-15 | 4.048e-15 | 8.339e-06 |
| mu=mt | eps^-3 | re | -1.6615e-07 | 1.390e-18 | 2.231e-11 | 1.996e-11 | 1.711e-01 |
| mu=mt | eps^-3 | im | 0.0000e+00 | -1.775e-18 | 2.848e-11 | 2.944e-11 | 1.757e-01 |
| mu=mt | eps^-2 | re | -4.7973e-08 | -1.323e-16 | 2.123e-09 | 2.145e-09 | 4.159e-05 |
| mu=mt | eps^-2 | im | 8.9378e-07 | -3.194e-16 | 5.127e-09 | 5.180e-09 | 9.509e-05 |
| mu=mt | eps^-1 | re | 5.9848e-07 | -4.009e-14 | 6.435e-07 | 6.330e-07 | 4.480e-03 |
| mu=mt | eps^-1 | im | -2.1404e-07 | 6.757e-15 | 1.084e-07 | 9.573e-08 | 4.731e-04 |

Worst: producer 5.95e-7 (mu^2 = 1 GeV^2) and 6.44e-7 (mu = m_t); review 5.84e-7 and 6.33e-7.

H^(2,n_l^1) (per light flavour, exp measure, GeV^-2):

| scale | producer | review | abs difference | / sigma_comb |
|---|---|---|---|---|
| mu^2 = 1 GeV^2 | -3.6838222337e-4 + 5.417545011e-5 i | -3.6838222335901e-04 +5.4175450128868e-05 i | 1.1e-14 / 1.5e-14 | 0.0006 |
| mu = m_t | +6.34888654e-6 + 4.8043698e-6 i | +6.3488865739072e-06 +4.8043698218137e-06 i | 3.8e-14 / 1.3e-14 | 0.0008 |

Full-precision producer values: -3.6838222336978e-04 +5.4175450114012e-05 i and +6.3488865354369e-06 +4.8043698089167e-06 i.
sigma_lin (producer, eps^0): 1.528e-11 / 3.254e-11 (mu^2 = 1 GeV^2) and
3.666e-11 / 1.224e-10 (mu = m_t). sigma_lin is a linear sum of public tolerances and bounds, not a 1-sigma uncertainty.

RG check: integrate dH/dln mu = a [G0 H1_nl + 4 beta0_l H1_non-nl + 4 beta0_pure H1_nl] + a^2 [G1_nl + 2 beta1_l] P0 from mu^2 = 1 GeV^2 to mu = m_t (Gauss-Legendre, 8/12/16 nodes) and compare with the direct H(mu = m_t). Mismatch 7.83e-13 / -1.88e-13, i.e. 0.022 / 0.002 sigma (review); `verify.py` recomputes it (about 0.02 sigma, gate 0.05 sigma).

eps^-1 sigma_lin attribution (mu^2 = 1 GeV^2): the nonabelian-top-vertex-light-bubble family (`benchmarks/qqbar-topside-three-gluon-six`)
carries 0.901 (Re) / 0.744 (Im) of sigma_lin, light-bubble-boxes 0.069, penta-bubble 0.012; the rest is below 1e-6.

## What verify.py checks

manifest; pins of the producer and review records; metadata (`new_graphs = 0`, four precision upgrades); ledger
uniqueness and counts; label sha256 pins; D107-D110 4-chart transport (<= 1e-13 of the order scale) and review
agreement; X agreements; Born m dB/dm from Dirac traces, SU(3) colour correlators and one-loop counterterms; an
independent recomputation of the UV renormalisation and Becher-Neubert IR subtraction at both scales (8/8 poles,
H equal to the stored values); the producer sigma_lin; the RG check; a live cross-check against the sibling
`benchmarks/` packages (all 83 public inputs and the golden eps^1), skipped with an explicit notice in a sparse
clone of this directory alone; and a privacy scan (sha256 digests only, 0 hits). Negative controls that must fail
loudly: drop D114 (mu^2 = 1) / D014 (mu = m_t), flip D107, X x 1.01 (H shifts, poles invariant), light beta_0 x 2,
one-loop UV counterterm x 2, tampered manifest, bad D107 transport, altered label, new_graphs = 1, a live
public-input mismatch, and five privacy canaries.

## Files

- `results.json`: metadata, release items and labels, ledger, D107-D110, X, closure, H, RG, sigma attribution
- `fixtures/public-inputs.json`: snapshot of the 83 public inputs and one-loop inputs read from the sibling packages (with their sha256)
- `verify.py`: the verifier
- `MANIFEST.sha256`: sha256 of every file
