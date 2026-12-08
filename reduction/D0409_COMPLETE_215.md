# Complete single-face sector-215 contribution for native D0409

The 90 signed integrals in the crossed sector-215 daughter of the D0409 edge-12 face give **$165266.8200-51345.3336i$** using the affine spin fit at finite order for the archived 500 GeV point, helicity 5 and ordered colour 0. All proper integrals in this daughter have been reduced. The other sector-95 daughter and sources from other native faces contribute separately to the graph. The normalization uses two raw $d^Dk/(i\pi^{D/2})$ integrations, $D=4-2\epsilon$, $m_t^2=\mu^2=1$ and the native unit couplings. [Complete signed Laurent table and routing witnesses](fixtures/two-loop-gg-d0409-complete-215-physical.json) · [Definition of the original single-face numerator](D0409_E12.md)

| Power of $\epsilon$, affine spin fit | Real part | Imaginary part |
|---:|---:|---:|
| −4, cancellation residual | $-2.57\times10^{-11}$ | $-2.15\times10^{-11}$ |
| −3 | 530.56661 | 536.45030 |
| −2 | −5873.96608 | 6755.25283 |
| −1 | −7265.9885 | −11324.3251 |
| 0 | 165266.8200 | −51345.3336 |

The fourth-order pole is nonzero for the pinned binary64 numerator when its coefficients are carried as exact dyadic rationals and the published rational canonical weight-zero constants are used. Three previously isolated terms cancel exactly over $\mathbb{Q}$ at this order. The original one-scale integral contributes $0.00041889036677823945+0.04578552037549533i$, its additional 317-word sunset branch contributes $-0.19290434132795448-21.084816298327645i$, and the other 3,015 restored words contribute $0.19248545096117625+21.03903077795215i$. The entire surviving value comes from the ten earlier canonical directions. The T1[85,86] weight-zero inputs vanish. The authors determined their tabulated canonical constants numerically with AMFlow. T1[1] and T1[4] also have independent analytic gamma-function normalizations here. The archive gives the actual rational numerators and denominators of the residual. [Exact signed cancellation](fixtures/two-loop-gg-d0409-complete-215-leading-pole.json) · [Published rational boundary constants, Appendix A](https://arxiv.org/abs/2312.08131)

The preceding seven-family calculation left 4,023 signed words. Of these, 691 vanish by a massless scale-free subintegration and 317 reduce to a known massless T1[4] sunset. The final 3,015 words produce sixteen independent raw directions over thirteen sectors. The 3,015-word finite increment is $178187762.43649326+117950460.48885357i$ and the 317-word increment is $-177802573.69057971-118043651.66779531i$. The complete result sums the signed high-precision contractions. Both canonical master transports use the same equations with different starting boundaries and paths. Their difference on the complete finite part is $1.1510\times10^{-23}-1.9033\times10^{-23}i$. Summing the original subgroup allowances separately gives a conservative scalar allowance of $5.915\times10^{-17}$. [Seven-family transfer and massless branch](D0409_LOWER.md) · [Independent canonical boundary sources](../benchmarks/two-loop-D0409-independent-sources.json)

All five- and six-line contributions from the earlier stage and the 3,015-word lower result use canonical weights through $\epsilon^4$ or less. The sixteen new directions are T1[1,4,5,6,7,8,9,10,17,18,19,22,23,24,25,26]. T1[1] is reached by the native shifts $K=k+p_t$, $L=l+p_1$, giving $K^2-1,L^2,(K+L-p_t)^2$ with $p_t^2=1$. T1[4] uses $K=k+p_1+p_2$, $L=l+p_1$ and $Q=p_1+p_2$ with $Q^2=s$. All other directions use the signed top-antitop crossing for the seven-line parent. A separate parser evaluated the literal published T1 insertion definitions against the raw-to-canonical rotation at four exact regulators and three independent propagator assignments for each direction, 192 identities in total. The signs of $\sqrt{C_1},\sqrt{G_2},\sqrt{G_3},\sqrt{G_4},\sqrt{G_5}$ were checked on arrival from both physical paths. [Complete rotation and original basis equations](fixtures/two-loop-gg-d0409-complete-215-physical.json) · [Signed physical roots](../benchmarks/two-loop-D0409-subsector-roots.json)

The final 13-sector search took 43.14 s and selected 18,527 ordinary equations plus sixteen master definitions. It retained every nonzero proper column of those equations, yielding 5,624 individual in-sector targets across all thirteen stages. Original physical inputs in earlier stages feed some of the same lower integrals. Sets with two- and three-dot limits, numerator degree five and total degree six sufficed. Full search statistics and all eleven signed indices per seed are retained. A first survey selected pivot columns without resolving their transitive dependencies. Its reduced source list failed a new-field rank check. The reported numbers use the regenerated plan with the complete original-row closure. [Accepted source rows, failed smaller seed bounds and exact output coefficients](fixtures/two-loop-gg-d0409-complete-215-ordinary.json.gz)

Reconstructing 32 real and imaginary output coefficients over $\mathbb{Q}(\epsilon)$ took 440.93 s, 496 CRT primes and 20,854 attempted regulator evaluations. The CRT modulus has 14,830 bits. There were 19,354 fitting points and 1,488 per-prime held-out regulator points. The remaining probes checked independent fields. A standard-library implementation differentiated the signed propagators again and performed separate uncut row elimination. It matched all 32 coefficients at $p=1210039931,\epsilon=13/41$ and at $p=1201000061,\epsilon=17/53$. The second replay reversed the order of the source equations. Both also verified the in-sector reductions of all 5,624 targets. [Exact coefficient bundle](fixtures/two-loop-gg-d0409-complete-215-ordinary.json.gz) · [Independent direct derivative implementation](cluster/replay_d0409_deep.py)

Enforcing affine spin dependence on the shared binary64 inputs changes the full sector-215 finite component by $+8.354337265817710\times10^{-7}-2.065490665108789\times10^{-7}i$. The fourth-order coefficient changes to $-2.57096719022\times10^{-11}-2.14972834704\times10^{-11}i$. The exact dyadic residual is consistent with numerical cancellation in the source. The fit comparison leaves the total numerator uncertainty open. The entire signed source difference was reduced directly from 1,594 non-scaleless original proper words to 26 complex raw directions across nineteen sectors. The independent lift took 418.46 s for 368 primes, 11,003 CRT bits and 10,340 regulator probes. Both finite-field controls give the exact input superposition in all 52 components. [Independent spin-source comparison](fixtures/two-loop-gg-d0409-complete-215-affine.json) · [Exact source difference and 19-sector replay](fixtures/two-loop-gg-d0409-complete-215-affine-ordinary.json.gz) · [Combined edge-12 chart](D0409_COMPLETE_E12.md)

## Replay

From the repository root, run the two field checks using Python's standard library. The script verifies the exact fitted complex weights at both points and compares them with the independent original-row results. [Reusable verifier and regeneration script](examples/replay_d0409_deep.sh)

```bash
work=$(mktemp -d)
bash reduction/examples/replay_d0409_deep.sh "$work" verify
```

For the full modular construction and physical Laurent convolution, point `T1_BASIS` at the published ancillary `anc/T1/basis.m`. With `T1_WEIGHT0` set to the machine-readable `pentagonbasis_weight0.m`, the script also reproduces the exact rational fourth-order pole. [Ordinary source search and modular fit](examples/d0409_deep.rs) · [Canonical convolution](examples/d0409_deep_value.rs) · [Rational leading-pole calculation](examples/d0409_deep_pole.rs) · [Machine-readable weight-zero ancillary data](https://arxiv.org/abs/2611.12661)

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_deep --example d0409_deep_value --example d0409_deep_pole
work=$(mktemp -d)
T1_BASIS=/path/to/anc/T1/basis.m T1_WEIGHT0=/path/to/pentagonbasis_weight0.m \
  bash reduction/examples/replay_d0409_deep.sh "$work" regenerate
```
