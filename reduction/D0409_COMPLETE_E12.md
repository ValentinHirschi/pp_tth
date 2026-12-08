# Complete D0409 edge-12 contact contribution at 500 GeV

At the archived 500 GeV event the bare edge-12 contribution is **$206921.9484+54162.2406i$** for native helicity 5 and ordered colour 0, using the spin fit constrained by the graph's affine dependence on $D_s$. The source includes the eight-line numerator induced onto edge 12 and the native contacts on that face. An exact seven-line identity assigns 180 signed tensors to paper T1 sector 95 and 90 to sector 215. The calculation includes all descendants of both daughters. The two-loop measure is $d^Dk/(i\pi^{D/2})$ per loop, with unit couplings, $m_t^2=\mu^2=1$, and $D=4-2\epsilon$. This is one oriented light-quark graph projection. Other faces, mixed contacts and the companion orientation enter the full amplitude. [Signed scope and daughter identity](D0409_E12.md) · [Both fixed-input Laurent series at replay precision](fixtures/two-loop-gg-d0409-complete-e12.json)

| Laurent order, affine spin fit | Real part | Imaginary part |
| ---: | ---: | ---: |
| $\epsilon^{-4}$, cancellation residual | $-1.16\times10^{-11}$ | $-9.47\times10^{-12}$ |
| $\epsilon^{-3}$ | $-511.24891$ | $129.92572$ |
| $\epsilon^{-2}$ | $-11442.19445$ | $-5080.11610$ |
| $\epsilon^{-1}$ | $13319.8535$ | $-34498.7487$ |
| $\epsilon^0$ | $206921.9484$ | $54162.2406$ |

The finite contributions from sectors 95 and 215 are $41655.1284+105507.5742i$ and $165266.8200-51345.3336i$, respectively. Enforcing affine spin dependence changes their sum by $+1.40\times10^{-6}-1.22\times10^{-6}i$. Both fits use the same binary64 $D_s=6,8$ samples. The affine fit removes a spurious quadratic term and improves the held-out $D_s=9$ checks, whose largest scaled residual is $7.58\times10^{-11}$. The observed shift measures sensitivity to the fit. A total numerator uncertainty still requires an independent higher-precision calculation. The fourth-order magnitude drops from $1.30\times10^{-10}$ to $1.50\times10^{-11}$. The archived rational fractions certify the residuals for the stored dyadic samples. These data are consistent with numerical cancellation and leave the exact physical coefficient undetermined. [Native spin certificate](../benchmarks/two-loop-D0409-spin-dimension-bound.json) · [Complete sector-215 calculation](D0409_COMPLETE_215.md)

The two scalar transports use the same canonical differential equations, separate published boundaries $s_4,s_0$ and different contours. The finite path difference has magnitude $3.18\times10^{-23}$. For each canonical master and Laurent order, summing all signed coefficients before propagating its scalar error gives finite per-component allowances of $3.69\times10^{-19}$ from $s_4$ and $3.55\times10^{-20}$ from $s_0$ for either fit. These are conditional on the reported scalar errors. The earlier piecewise sum was $5.93\times10^{-17}$ and counted large cancelling coefficients of T1[4] separately. The convolution uses canonical weights through four. The rational reconstruction varies $\epsilon$ at this fixed physical event. [Signed-weight error propagation and both paths](fixtures/two-loop-gg-d0409-e12-shared-master-errors.json) · [Canonical scalar sources](../benchmarks/two-loop-D0409-independent-sources.json) · [Sector-95 fits](fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz)

The independent audit checked all 270 daughter assignments. Its original coefficient test at $p=1000000447$, $\epsilon=11/37$ used the 26th lifting prime in both daughters. Repeating the reversed momentum equations at $p=1300000003$ and the same regulator reproduced all 34 real and imaginary coefficients of the sector-95 original source and all 32 of sector 215. The new prime is absent from the original and difference fits, their recorded controls and the ordinary plans. [Held-out residues for both daughters](fixtures/two-loop-gg-d0409-e12-fresh-field.json) · [Independent replay](cluster/verify_d0409_e12_fresh.py)

The signed combination with edge 9 evaluates the eight-line terms once and includes the native single-face contacts on both edges. The union comprises 105 native numerator terms. [Two-face result and direct test of the relative sign](D0409_COMPLETE_E9.md)

## Returning sector 95 to the ordinary family

The prior tensor integration leaves two canonical directions T1[78,79] and 226 proper outer integrals with an inner massless bubble $B_{11}(Y)$, $Y=(k+p_1)^2=D_8$. For central power $c\ge0$, the gamma functions of the inner two-point integral give

$$
B_{c+1,1}(Y)=B_{1,c+1}(Y)=R_c(\epsilon)Y^{-c}B_{11}(Y),\qquad
R_c(\epsilon)=\prod_{j=0}^{c-1}\frac{2\epsilon+j-1}{j+1}.
$$

Divide the physical coefficient by $R_c$ and raise either $D_5=l^2$ or $D_7=(l+k+p_1)^2$ to $1+c$. For $c<0$ retain the undotted inner lines and put the power of $Y$ in the native numerator. The change $l\mapsto-l-k-p_1$ exchanges the two dot placements and preserves all spectator denominators. This restores the full, uncut native eleven-index family with ordinary integer powers. The two null massless three-line sectors with invariant $p_1^2$ or $p_2^2$ account for eight of the 226 physical tensors. The remaining 218 physical words and the 76 additional non-scaleless exchange controls give 294 distinct input tensors. [Original fractional weights](fixtures/two-loop-gg-d0409-e12-95-canonical.json.gz) · [Native scalar embedding](examples/d0409_s95_input.rs)

At the exact rational archive kinematics, a 12-sector ordinary IBP search took 67.59 s and retained 12,046 momentum-derivative equations plus 17 integer master definitions. Uncut tails give 2,832 incoming tensors across all stages. The largest required seed bound was four dots, numerator degree six, total degree seven. The signed 34 real and imaginary coefficients had numerator and denominator degrees at most nine in $\epsilon$. The pinned fit took 68.95 s for 240 primes, a 7,176-bit CRT modulus and 5,800 regulator probes including 5,068 training samples. The independent signed numerator difference used another 240 primes and 5,800 samples in 66.87 s. [Ordered seeds, full rational coefficients, probe counts and timings](fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz)

The 17 lower directions use T1[5–8,17–21,39–46]. The original T1 insertions passed 204 rational checks at four regulators and three independent propagator assignments per direction. Both physical paths give the same 190 complex scalar entries in the D0409 and D0937 archives, for these 17 rows and the two upper rows through weight four. The routes with dots on opposite inner lines agree on all 34 physical weights at $p=1210039931,\epsilon=13/41$ and $p=1201000061,\epsilon=17/53$. A separate momentum-space implementation recovered the latter with the original equations reversed. Thirteen independently integrated one-scale massless tensors and eight scaleless tensors reproduce all 714 expected signed-field coefficients across both primes. [Independent ordinary and gamma tests](cluster/verify_d0409_s95.py) · [D0409 transport inputs](../benchmarks/two-loop-D0409-matched-masters.json) · [Common scalar values in the D0937 calculation](../benchmarks/two-loop-D0937-planar-daughters.json)

## Reproduction

From the repository root, build the isolated native examples. The quick replay verifies the ordinary tensor identities, the exchanged dot placement, the one-scale subfamily, the final combined output and the path-specific scalar error propagation. The complete quick replay including the held-out prime took 49.98 s. The scalar error check also runs on its own with `python3 -B reduction/cluster/d0409_shared_master_errors.py`.

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_s95_input --example d0409_deep --example d0409_deep_value \
  --example d0409_deep_pole --example d0409_full_affine --example d0409_e12_complete
work=$(mktemp -d)
bash reduction/examples/replay_d0409_complete_e12.sh "$work" verify
```

To rediscover the 12 ordinary systems, lift both spin inputs and repeat the scalar convolution, pass `regenerate` and the two published ancillary files. Build the native source examples listed in the numerator replay first. If the original and alternative source directories already exist from that replay, point `D0409_AFFINE_SOURCE_DIR` to their parent directory. The complete 19-sector source-difference calculation for sector 215 has its own replay. Both scripts use CPU and GNU multiprecision arithmetic. [Native source replay](D0409_AFFINE.md) · [Complete e12 replay](examples/replay_d0409_complete_e12.sh) · [Sector-215 spin-input replay](examples/replay_d0409_full_affine.sh)

```bash
export T1_BASIS=/path/to/anc/T1/basis.m
export T1_WEIGHT0=/path/to/pentagonbasis_weight0.m
work=$(mktemp -d)
bash reduction/examples/replay_d0409_complete_e12.sh "$work/e12" regenerate
bash reduction/examples/replay_d0409_full_affine.sh "$work/sector215" regenerate
```
