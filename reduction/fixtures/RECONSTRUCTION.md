# One-loop rational reconstruction

Run the example from the isolated reduction workspace. It accepts a family name, a rational-map path, a probe-report path and an optional exact mass ratio. The following commands replay the full four-line coefficient table on the shared Linux host.

```sh
cargo build --release --locked --offline -j4 --example reconstruct
flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/reconstruct box-full \
  fixtures/box-full-reconstruction.json fixtures/box-full-reconstruction-metrics.json 12/23
```

The runtime reads five maps from the package's `data/reductions/` directory. From `reduction/`, a paper-mass replay uses the following paths. Its metrics remain with the other benchmark measurements.

```sh
flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/reconstruct closed-top-triangle-de \
  ../data/reductions/closed-top-paper-triangle-de-reconstruction.json \
  fixtures/closed-top-paper-triangle-de-reconstruction-metrics.json 12/23
```

The other packaged maps are `bubble-reconstruction.json`, `gluon-triangle-reconstruction.json`, `triangle-de-reconstruction.json` and `closed-top-triangle-de-reconstruction.json`. The remaining maps and all probe reports are in `reduction/fixtures/`. Build the independent box verifier from the parent workspace with `cargo build --release --locked --example master_bank`. The `PP_TTH_BOX_ORACLE` environment variable accepts an alternate path to that executable.

The reduction workspace pins RustRed to `af92d53d7db0a6c53e1b14c98bbce10569c8edd4` and Symbolica to `394f6e16d97823ac3920e95a5537741a26622dcd`. RustRed supplies the numerical IBP rows, prime and point streams, Newton/Thiele interpolation and CRT/Wang/MQRR lifting. The dense linear solves use Symbolica's finite-field matrix arithmetic. The on-shell external constraints and the fixed mass ratio enter the numerical IBP family. Its independent invariants are sampled at generic finite-field points. [Pinned Cargo manifest](../Cargo.toml)

The compact massive families fix $m_H^2/m_t^2=12/23$. The physical five-master triangle connections default to $1562500/3003289$. All scalar products use units of $m_t^2$. The first variable $d$ is the spacetime dimension. Each coefficient is a pair of sparse polynomials with ordered exponent vectors and exact rational strings. The first nonzero denominator term in lexicographic exponent order has coefficient one.

| Example | Variables after $d$ | Reconstructed quantities |
| --- | --- | --- |
| `bubble` | $s$ | Two dots, scalar-bubble derivative and fermion vacuum polarization |
| `gluon-triangle` | $s$ | Transverse massless-fermion vertex and its first two tensor moments |
| `triangle` | $a,b$ | Three dotted triangle top coefficients at $a=(p_t-p_1)^2$ and $b=(p_2-p_{\bar t})^2$ |
| `triangle-de` | $a,b$ | Both full derivative matrices for masters $111,110,101,011,010$, internal masses $0,1,1$ |
| `closed-top-triangle-de` | $a,b$ | Both matrices in the same physical ordering with three unit internal masses |
| `box` and `box-full` | $s,a,b$ | Four dotted heavy-box targets, $a=2p_1\cdot p_H$ and $b=2p_2\cdot p_H$. The full table retains all eleven RustRed masters |
| `box-de` | $s,a,b$ | Three full derivative matrices for the nine physical heavy-box masters |
| `pentagon` and `pentagon-boxes` | $s,x_{13},x_{14},x_{23},x_{24}$ | Five dotted pentagon targets onto the top master and all five four-line masters, respectively. Each $x_{ij}$ is twice an incoming momentum dotted with the outgoing top or antitop |
| `pentagon-survey` | Same five pentagon invariants | Measured scalar and coordinate degrees of all 115 coefficients across the twenty-three RustRed masters |
| `rank-three`, `rank-three-first` and `rank-three-survey` | $s,t_{13},t_{14},t_{23},t_{24}$ | The five projected $D_j^3$ targets of the $gg$ graph D099, $t_{ij}=1-x_{ij}$. The first two modes request the four-line master left after each pinch, for all five targets or just $D_0^3$. The survey covers every master coefficient of the five targets |

## How probes are counted

A probe evaluates every requested target and master coefficient at one prime and one coordinate vector. RustRed supplies distinct 62-bit primes immediately below $2^{62}$. The degree survey uses RustRed’s Newton/Thiele interpolation on independent affine lines at two primes. The dense fit uses all monomials through the observed numerator and denominator total degrees. The guided fit tests the irreducible factors of propagator-based modified Cayley and Gram determinants against each sampled denominator. Each unknown residual denominator retains unrestricted dependence on dimension and kinematics within the observed degree bound. This adaptation follows the univariate denominator tests used in massless five-point amplitude reconstruction. [Abreu et al.](https://arxiv.org/abs/1904.00945)

After clearing matched denominators, outputs with identical candidate numerator supports share one Vandermonde matrix and use separate right-hand sides. RustRed accumulates CRT residues and races rational reconstruction methods for each normalized coefficient. A fit becomes eligible for export after stabilization across primes and verification at eight off-slice points on each of two unused primes. The report identifies the independent implementation used for those final samples. Each of the two physical triangle connections additionally satisfies the exact rational zero-curvature identity for all 25 matrix entries.

When the total-degree ansatz exceeds the matrix limit, separate coordinate-line probes bound each variable’s degree. If the cleared numerator still has too many candidate monomials, multiplicative progressions identify its nonzero monomials from the characteristic roots of a Berlekamp–Massey recurrence. The code checks that the candidate monomial images are distinct, demands the same support on two unused primes and fits the coefficients on independent multivariate points. The candidate set and the sequence length have finite bounds, and a large residual denominator can still make a fit impractical. [Ben-Or and Tiwari](https://doi.org/10.1145/62212.62241)

The report counts attempts, successful samples, oracle errors, fitting primes, prime restarts, validation and elapsed time. Both methods use the same prefix of each training-point stream for a matched comparison. Discovery and held-out verification are executed once. The standalone totals charge those phases to each method. The comparison total counts every oracle invocation actually executed, including repeated training inputs between methods. Fixture timings include selection, reduction, interpolation and verification wherever indicated by their field names.

## Resource settings

The reference run permits 1,300 independent unknowns in each dense linear fit, 100,000 candidate monomials per output for sparse root identification, 8,192 consecutive samples per geometric progression, and 32 training primes. The environment variables `PP_TTH_DENSE_UNKNOWNS`, `PP_TTH_SPARSE_CANDIDATES`, `PP_TTH_SPARSE_SAMPLES` and `PP_TTH_LIFT_PRIMES` override these budgets. The training-prime budget accepts 2 through 4,096. Held-out primes remain disjoint for all supported training budgets. Each metric file records the settings actually used. A smaller budget provides a repeatable way to measure failure and measure the linear complexity of a difficult coefficient on a genuine geometric sequence. For a polynomial numerator over the tested denominator, this complexity bounds the number of its nonzero monomials from below.

For the heavy box, the momentum-space solver differentiates the external chord Gram matrix and reduces the resulting signed integrals in RustRed. Opposite orientations of the equal-mass tadpole coincide. The four equal-mass triangles with one null chord are divided differences on four squared-momentum arguments. This gives the exact relation $aI_{1110}=(s-b)I_{1011}+(a-s)I_{1101}+bI_{0111}$ used to project the raw Laporta columns onto nine physical masters. The final 16 checks use a separately compiled projective Feynman-parameter solver on the same physical basis. The first timed 16-point comparison took 0.010798552 s and predates executable-digest capture. The common release run records the SHA-256 of the live verifier alongside its own timing.

The native `box_curvature` example reads the exported fractions, differentiates them in $\mathbb{Q}(d,s,a,b)$ and forms the three commutators. Common polynomial factors cancel after rational-function additions and multiplications. The native reconstruction also checks all 243 curvature components at eight generic points on each of two unused primes. From `reduction/`, the native proof is reproducible with the following commands.

```sh
cargo build --release --locked --offline -j4 --example box_curvature
flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/box_curvature \
  fixtures/box-de-reconstruction.json fixtures/box-de-native-exact-curvature.json
```

A separate computer-algebra check clears the denominators in $\mathbb{Q}[d,s,a,b]$ and sends the explicit polynomial identities to Singular 4.4.1. It proves all 81 entries for each of the three axis pairs. The supplemental driver uses the `Singular` executable on `PATH` or the executable named by `SINGULAR`.

```sh
python3 examples/verify_connection.py fixtures/box-de-reconstruction.json \
  fixtures/box-de-exact-curvature.json
```

## Measured release campaign

Every row below used the same optimized reconstruction executable. The training columns show probes per prime multiplied by the actual number of training primes. The first prime fixes the modular coefficients and subsequent primes lift them. Additional guided discovery includes independent single-coordinate lines and geometric sequences. Standalone totals include every attempted probe in the indicated method. The calculation is reproducible from the artifact/metric pair, solver versions, binary digests and commands in [the campaign manifest](reconstruction-campaign.json).

| Coefficients | Outputs | Affine survey | Dense training | Extra guided discovery | Guided training | Held out | Standalone dense | Standalone guided |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Massless bubble | 4 | 12 | 6 × 2 | 0 | 4 × 2 | 16 | 40 | 36 |
| Massless fermion vertex | 3 | 18 | 13 × 2 | 0 | 11 × 2 | 16 | 60 | 56 |
| Triangle, top | 3 | 18 | 30 × 2 | 0 | 21 × 2 | 16 | 94 | 76 |
| Physical mixed triangle DE | 50 | 28 | 91 × 4 | 0 | 36 × 3 | 16 | 408 | 152 |
| Physical closed-top triangle DE | 50 | 28 | 91 × 4 | 0 | 36 × 3 | 16 | 408 | 152 |
| Closed-top triangle DE, 12/23 | 50 | 28 | 91 × 2 | 0 | 36 × 2 | 16 | 226 | 116 |
| Box, top | 4 | 16 | 30 × 2 | 0 | 16 × 2 | 16 | 92 | 64 |
| Box, all masters | 44 | 24 | 140 × 2 | 0 | 71 × 2 | 16 | 320 | 182 |
| Box DE | 243 | 36 | 456 × 2 | 0 | 127 × 2 | 16 | 964 | 306 |
| Pentagon to five boxes | 25 | 44 | over budget | 1,462 | 325 × 2 | 16 | over budget | 2,172 |
| D099 cubic numerator to four-line master | 1 | 42 | over budget | 4,766 | 1,156 × 2 | 16 | over budget | 7,136 |
| Pentagon, top | 5 | 28 | 924 × 2 | 0 | 463 × 2 | 16 | 1,892 | 970 |

For the fully multiscale pentagon top coefficient, dense training took 33.399 s and guided training took 1.296 s. The actual elimination times were 32.467 s and 0.837 s. Clearing the matched denominator reduces the number of columns and lets five numerators share an elimination. This explains why the wall-time improvement exceeds the factor gained in probe counts.

The five-by-five pentagon-to-box table exposes the cost of discovering the numerator support. Each of the two independent geometric progressions used 652 points to identify at most 324 nonzero monomials. The supports were then fitted and lifted on independent generic points.

The whole 5 × 23 pentagon degree survey used 410 probes. Every denominator matched the factor alphabet. The hardest individual raw tadpole column had numerator and denominator total degrees 23 and 25. Its naïve ansatz has 1,211,300 independent scalar unknowns. Even after clearing the denominator and imposing the measured degree in each variable, 223,739 candidate numerator monomials remain. These are measured degrees and derived ansatz sizes. The delivered pentagon rational maps cover the top and all four-line master columns. The degree survey covers all 115 entries.

An additional full-table attempt raised the sparse candidate cap to 250,000. A genuine prefix of 2,048 consecutive geometric IBP evaluations had linear complexity 1,024. With the denominator factors confirmed on the two independent affine slices, any polynomial reproducing that cleared coefficient must have at least that many nonzero terms. Including repeated degree discovery, this bounded experiment issued 2,458 probes. Its evidence is in [the sparse attempt record](pentagon-full-sparse-attempt.json).

For the genuine projected $D_0^3$ coefficient onto its four-line master, two independent geometric progressions identified the same 1,155-term numerator. Its expanded denominator contains 30 terms. Independent Laporta pivot searches checked all 16 held-out points. The other four cubic projections reached a linear complexity of 4,096 on 8,192 consecutive evaluations of the full five-output fit. These are lower bounds on the numbers of numerator terms over the tested denominators. With discovery included, the bounded five-output attempt used 8,452 probes. [Five-output sparse attempt](rank-three-full-sparse-attempt.json)

The separate D099 degree survey tested all 110 coefficients of the same five targets onto the 22 raw masters in 458 calls. The largest naïve scalar fit has 970,514 unknowns and measured numerator/denominator degrees 24/22. The largest coordinate-bounded numerator set across all columns has 300,681 candidate monomials. [Cubic-target degree survey](rank-three-degree-survey.json)
