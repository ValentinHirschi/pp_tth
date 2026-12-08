# Complete D0409 edge-12 contact contribution at 500 GeV

The native eight-line numerator induced onto edge 12 and the native single-face edge-12 contacts give a bare finite contribution of **$206921.94842869308433+54162.24059288474959i$** at the archived 500 GeV event for helicity 5 and ordered colour 0. The source is one oriented light-quark graph with unit couplings, $m_t^2=\mu^2=1$, $D=4-2\epsilon$ and measure $d^Dk/(i\pi^{D/2})$ per loop. The exact seven-line identity assigns 180 signed tensors to paper T1 sector 95 and 90 to sector 215. Both daughters and every one of their lower-sector integrals enter these numbers. Native numerator monomials on other faces, mixed contacts and the companion orientation also enter the whole-graph or amplitude result. [Signed physical scope and daughter identity](D0409_E12.md) · [Combined machine-readable Laurent coefficients](fixtures/two-loop-gg-d0409-complete-e12.json)

| Laurent order | Real part | Imaginary part |
| ---: | ---: | ---: |
| $\epsilon^{-4}$ | $5.09640378520\times10^{-11}$ | $-1.19824007212\times10^{-10}$ |
| $\epsilon^{-3}$ | $-511.248905502189$ | $129.925720616986$ |
| $\epsilon^{-2}$ | $-11442.194450819124$ | $-5080.116100193353$ |
| $\epsilon^{-1}$ | $13319.853484146453$ | $-34498.748661362993$ |
| $\epsilon^0$ | $206921.948428693084$ | $54162.240592884750$ |

Sector 95 contributes $41655.12838031733692+105507.57418959737099i$ at finite order. Sector 215 contributes $165266.82004837574742-51345.33359671262141i$. Transport from the two published physical sources gives a signed finite difference of $3.0571\times10^{-23}+8.7104\times10^{-24}i$ for the combined chart. The sum of the per-master transport error bounds is $5.94\times10^{-17}$. The convolution reaches canonical weight four. [Complete sector-215 calculation](D0409_COMPLETE_215.md) · [Signed sector-95 reductions and scalar convolutions](fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz)

The alternative fit to the native $D_s=6,8$ spin samples enforces the graph's proved affine spin dependence. It shifts the finite result by $+1.40256372301980\times10^{-6}-1.22489713029435\times10^{-6}i$. The alternative fourth-order pole is $-1.16023054633\times10^{-11}-9.46962595724\times10^{-12}i$. Both original and alternative fourth-order coefficients are exactly nonzero for their specific dyadic inputs and the rational canonical weight-zero constants published in Appendix A. The compact result contains the rational fractions. These statements concern the selected native chart. The physical value's sensitivity to the numerator fit is larger than the scalar transport error. [Native spin certificate](../benchmarks/two-loop-D0409-spin-dimension-bound.json) · [Complete sector-215 source comparison](fixtures/two-loop-gg-d0409-complete-215-affine.json) · [Published normalization constants](https://arxiv.org/abs/2312.08131)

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

From the repository root, build the isolated native examples. The quick replay verifies the ordinary tensor identities, the exchanged dot placement, the one-scale subfamily and the final combined output.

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
