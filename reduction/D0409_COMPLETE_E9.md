# D0409 edge-9 reduction and the two native contact faces

For the archived 500 GeV event, the bare edge-9 contribution is **$-208253.2191+1809.4550i$** at finite order. The signed sum with edge 12 is **$-1331.2707+55971.6956i$** using the native numerator fit constrained by the graph's affine dependence on $D_s$. It includes 105 of the 5,309 native numerator words of the oriented light-quark graph D0409 at helicity 5 and ordered colour 0. The calculation uses unit couplings, $m_t^2=\mu^2=1$, $D=4-2\epsilon$ and $d^Dk/(i\pi^{D/2})$ per loop. [Joint result for both fixed spin inputs](fixtures/two-loop-gg-d0409-e9-e12-physical.json) · [Edge-12 calculation](D0409_COMPLETE_E12.md)

| Laurent order, affine spin fit | Edge 9, real | Edge 9, imaginary | Edges 9 and 12, real | Edges 9 and 12, imaginary |
| ---: | ---: | ---: | ---: | ---: |
| $\epsilon^{-4}$, cancellation residual | $3.94\times10^{-12}$ | $3.08\times10^{-12}$ | $-7.66\times10^{-12}$ | $-6.39\times10^{-12}$ |
| $\epsilon^{-3}$ | $-0.06991228$ | $-21.98297428$ | $-511.31881778$ | $107.94274634$ |
| $\epsilon^{-2}$ | $2086.68154$ | $-3352.30321$ | $-9355.51291$ | $-8432.41931$ |
| $\epsilon^{-1}$ | $10990.1032$ | $23352.2127$ | $24309.9567$ | $-11146.5360$ |
| $\epsilon^0$ | $-208253.2191$ | $1809.4550$ | $-1331.2707$ | $55971.6956$ |

The change from the original spin fit to the affine fit shifts the finite two-face result by $+6.02056\times10^{-7}-6.60706\times10^{-7}i$. Both use the same binary64 spin samples. The fourth-order residual goes from $+3.3583\times10^{-11}-9.1193\times10^{-11}i$ to $-7.6610\times10^{-12}-6.3882\times10^{-12}i$. The archive certifies these nonzero residuals exactly for the two dyadic sources and published rational weight-zero boundary constants. The size and spin-fit sensitivity are consistent with cancellation. An independent higher-precision numerator would be needed to resolve the physical coefficient and its uncertainty. [Native spin certificate](../benchmarks/two-loop-D0409-spin-dimension-bound.json) · [Exact fourth-order residues and both spin fits](fixtures/two-loop-gg-d0409-e9-e12-physical.json)

The $s_4$ and $s_0$ boundary transports use the same canonical differential equations along separate contours. They give a signed finite difference of $-4.94\times10^{-24}-1.32\times10^{-23}i$ for edge 9 and $+2.56\times10^{-23}-4.45\times10^{-24}i$ for the two-face sum. Using each of the eleven common scalar rows once and adding its signed coefficients across both faces gives conditional finite per-component error bounds of $3.42\times10^{-19}$ from $s_4$ and $2.39\times10^{-20}$ from $s_0$. Switching those eleven e9 inputs from T2 to T1 shifts the $s_4$ answer by $-5.00\times10^{-25}+1.37\times10^{-25}i$. Keeping separate T1/T2 input values gives bounds of $6.38\times10^{-19}$ and $6.06\times10^{-20}$. [Signed common-master convolution and separate error estimates](fixtures/two-loop-gg-d0409-e9-physical-checks.json) · [T2 master values and direct causal integral checks](../benchmarks/two-loop-D0409-T2-matched-masters.json)

## Signed native supports

For each of the 84 eight-line ISP monomials, let $r$ be the total degree in the three irreducible scalar products. Native differentiation on the massless triangle gives

$$
(D-4+r)I(n)=I(n+e_6-e_5)+I(n+e_7-e_5)-I(n+e_7-e_8).
$$

The first two terms feed edge 9. The third feeds edge 12 with the opposite sign. Independent finite-field differentiation reproduced all 84 native rows at each of two regulator/prime assignments. Comparing the weighted original source with the two signed branches gave agreement for two independent assignments of integral values, both prime fields and both native spin fits. [Native Euler identities](fixtures/two-loop-gg-d0409-top-pinches.json) · [Independent source-partition replay](cluster/verify_d0409_e9_e12_partition.py)

The uncut native numerator contains 5,309 signed words. Exactly 20 have all eight physical lines, 15 cancel only $D_5$, and 70 cancel only $D_8$. These 105 distinct words constitute the two contact projections. Each top term is included once through its three signed daughters. The remaining 5,204 words include 50 cancelling both $D_5$ and $D_8$. The opposite fermion-loop orientation and counterterms also enter the full amplitude. For all 105 selected words, the three complex regulator coefficients from the affine spin fit match the complete uncut numerator component by component. Adding the stored high and low parts exactly and rounding once reproduces all 630 binary64 values. The computation uses the original measured binary64 coefficients for its pinned source and takes the exactly propagated difference for the independently fitted affine spin numerator. [Full uncut scalar support](../benchmarks/two-loop-D0409-uncut-scalar-numerator.json.gz) · [Alternative native spin numerator](../benchmarks/two-loop-D0409-spin-dimension-bound.json)

## Ordinary reduction on the signed T2 crossing

After integrating the massless subloop, the edge-9 source has 90 nonzero fractional words $B_{11}(X)X^{-c}\prod_{i=1}^4 T_i^{-a_i}$, with $X=k^2$ and $[T_1,T_2,T_3,T_4]=[D_1,D_2,D_3,D_8]$. It contains both full-spectator words $U_{-1},U_0$ and all 88 proper terms. Positive $c$ becomes an inner dot using

$$
B_{1+c,1}(X)=B_{1,1+c}(X)=X^{-c}B_{11}(X)\prod_{j=0}^{c-1}\frac{2\epsilon+j-1}{j+1}.
$$

Negative $c$ becomes an ordinary numerator. Consequently native $D_4$ is never a positive denominator. The actual native support is the six-line mask 235, which maps to all six paper T2 denominators under top-antitop exchange with the beams fixed. The correspondence is $\rho_1\leftarrow+e12$, $\rho_2\leftarrow-e7$, $\rho_3\leftarrow-e5$, $\rho_4\leftarrow-e6$, $\rho_5\leftarrow-e10$, $\rho_6\leftarrow-e11$, with signs referring to the routed momenta before squaring. [Original fractional edge-9 source](fixtures/two-loop-gg-d0409-e9-weighted.json.gz) · [Signed T2 witness](../benchmarks/two-loop-eight-line-classification.json) · [Native embedding and transverse numerator](examples/d0409_t2_input.rs)

The six-line native system uses its undotted corner and its $k^2$ insertion as two raw masters. A separate calibration source contains the actual T2 transverse integral $\mu_{11}/\rho_5$ in its real component and the undotted corner in its imaginary component. The calculation expands

$$
\mu_{11}=k^2-\tfrac14(2k\cdot p)^{\!T}G_{\rm ext}^{-1}(2k\cdot p)
$$

in all native propagator coordinates, retaining every term that cancels a spectator. The ordinary calibration row expresses this integral as a combination of all 19 raw directions. Its nonzero $k^2$ coefficient permits an exact substitution. All 38 real and imaginary substitution identities and 228 rational tests of the literal published T2 basis insertions passed. [Exact master conversion](examples/d0409_t2_value.rs) · [Regulator coefficients, ordered native rows and signed checks](fixtures/two-loop-gg-d0409-complete-e9-ordinary.json.gz)

The rational reconstruction varies the regulator at fixed rational kinematics. At the archived 500 GeV event, the ordinary search took 62.78 s for 14 sectors, 6,351 independent momentum derivatives and 19 master definitions. Their uncut tails supplied 1,399 intermediate integral targets. The full probe basis contained 164 native words, including both dot choices, the calibration terms and two known scaleless controls. Each of the pinned and difference fits used 144 lifting primes, 4,306 CRT bits and 3,782 regulator probes, taking 26.18 s and 27.70 s respectively. The calibration took 16 primes, 479 bits and 184 regulator probes in 1.36 s. All 19 published master rows contribute at this event, and their Taylor coefficients through weight four suffice for the finite part. [Detailed finite-field campaign](fixtures/two-loop-gg-d0409-complete-e9-ordinary.json.gz)

Exchanging the two inner bubble lines gives the same projection for the original source, the alternative source, their difference, and the transverse calibration at both verification points. A second ordinary-momentum implementation, using the reversed source-row order for one prime, reproduced all 38 entries of each fitted vector. An independent fit of the absolute alternative source used the opposite dot placement, 144 lifting primes and 3,496 regulator attempts in 19.55 s. The original source plus its propagated difference reproduced the alternative fit identically as a rational function of $\epsilon$ in each of the 38 raw and 38 canonical components. [Regeneration and exact source comparison](examples/replay_d0409_complete_e9.sh)

Independent expressions for five nonzero massless one-scale integrals, one scaleless integral and the massive on-shell word $(2,0,1,0,0)$ reproduced all 266 raw-master slots over both verification fields. In these conventions the massless sunset is T2[1] = T1[4] and the massive on-shell one is T2[4] = T1[1]. [One-scale integral controls](cluster/verify_d0409_t2_integrals.py) · [Independent massive beta integral](fixtures/two-loop-gg-d0409-e9-onshell-increment.json)

The two families share eleven canonical masters at this crossed event. The change of variables $l\mapsto-l-k-2p_1$ interchanges the squared native lines 10 and 11 while leaving outer lines 5, 6 and 7 fixed. Under the two signed routing witnesses, T2 propagators $\rho_{2,3,4,5,6}$ then map to T1 propagators $\rho_{1,2,3,5,8}$ in that order. Both the denominator powers and the complete published insertions coincide for T2 masters $[2,3,6,8,9,10,11,16,17]$ and T1 masters $[9,10,22,23,24,25,26,53,54]$. The two sunset identities supply the other pairings. The 55 complex coefficients across the four choices of source pair agree within $4.33\times10^{-26}$ in all 220 comparisons, using at most $0.021$ of the corresponding combined scalar errors. [Independent cross-family verifier](cluster/verify_d0409_t2_physical.py) · [Published basis definitions](https://arxiv.org/abs/2312.08131)

Transporting the 19 T2 masters through weight four took 1.19 s for preparation and 6.44 s for integration from $s_4$. From $s_0$ the same steps took 1.88 s and 15.46 s. The direct dimension-shifted pentagon integral for T2[19] reproduced weights three and four to relative differences of $5.46\times10^{-13}$ and $2.74\times10^{-6}$, respectively. Separate one-scale gamma expressions tested ten coefficients, and the six-line undotted soft expansion tested the first two weights of T2[18]. [Transport timings, direct integrals and scalar errors](../benchmarks/two-loop-D0409-T2-matched-masters.json)

For the original numerator the eleven common masters give approximately $-472491.0676-34093.2992i$ at finite order when evaluated from T1. The eight additional T2 masters give $+264237.8484+35902.7541i$. Independent rational series division reproduced all 380 signed individual-master contributions through finite order for the original numerator and the propagated source difference from both transports. The maximum scaled rounding difference was $4.69\times10^{-40}$. [Independent physical checks and signed sums](fixtures/two-loop-gg-d0409-e9-physical-checks.json)

## Reproduction

Build the three native examples and run the replay from the repository root.

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_deep --example d0409_t2_input --example d0409_t2_value
work=$(mktemp -d)
bash reduction/examples/replay_d0409_complete_e9.sh "$work" verify
```

Independent runs reproduced the original two result files in 16.42 s and 22.61 s using the compiled examples. Starting from the native numerator inputs and scalar table, rebuilding the ordinary plan, all four regulator fits and the physical contractions took 144.46 s and 159.9 s. Repeating the reversed ordinary equations at $p=1300000003$, $\epsilon=11/37$ reproduced all 152 real and imaginary coefficients for the four sources in 15.12 s and 15.66 s in separate runs. The verifier rejects primes already used for lifting, fit controls, plan discovery or the two recorded dot exchanges. The complete regeneration including this held-out check took 155.66 s with existing numerator and scalar inputs. The derived Laurent table omits elapsed times so it can be compared byte for byte after repeating the scalar transports. [Fresh field residues](fixtures/two-loop-gg-d0409-e9-fresh-field.json) · [Ordinary derivative replay](cluster/replay_d0409_deep.py) · [Independent physical verification](cluster/verify_d0409_t2_physical.py)

For the full native discovery, regulator reconstruction and physical contraction, use the published T2 basis and the machine-readable weight-zero table that contains both T1 and T2. To regenerate both raw numerator choices from scratch, also build the existing source examples in the spin-numerator instructions. An existing result from that source replay can be supplied in `D0409_AFFINE_SOURCE_DIR`. [Full replay](examples/replay_d0409_complete_e9.sh) · [Native spin-numerator generation](D0409_AFFINE.md)

```bash
work=$(mktemp -d)
T2_BASIS=/path/to/anc/T2/basis.m T1_WEIGHT0=/path/to/pentagonbasis_weight0.m \
  bash reduction/examples/replay_d0409_complete_e9.sh "$work" regenerate
```

To recompute the scalar table independently from the two published T2 boundaries, set `ancillary` to the extracted v2 `anc` directory. The table records both contours, source file hashes, the individual scalar errors and the measured transport times. Pass it as `T2_MASTERS` to the edge-9 replay. [Published differential equations and ancillary files](https://arxiv.org/abs/2312.08131v2) · [Archived scalar table](../benchmarks/two-loop-D0409-T2-matched-masters.json)

```bash
cargo build --release --locked --offline --example master_bank
work=$(mktemp -d)
flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
  "${CARGO_TARGET_DIR:-target}/release/examples/master_bank" d0409-t2 "$ancillary" \
  reduction/fixtures/two-loop-gg-d0409-source.json benchmarks/two-loop-eight-line-classification.json \
  > "$work/t2.json"
T2_MASTERS="$work/t2.json" bash reduction/examples/replay_d0409_complete_e9.sh "$work/replay" verify
```
