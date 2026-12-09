# Reconstruction, point evaluation and T1 transport

All times are wall seconds on a shared Linux login node. The producer recorded 384 logical CPUs and load averages of roughly 340–700. The original reconstruction, the independent review, and the Git-archive replay ran under different loads. Each range below refers to the stated workload. The JSON contains per-prime stages, check counts, rank-one and rank-two timings, and the cost-model inputs. [Machine-readable measurements](data/benchmarks.json) · [Fresh differential-equation receipt](data/master-transport.json)

## One-time discovery and reconstruction

The initial survey took 32.30 / 34.23 s for 336 *scalar probes* per mask (94 / 158). Its subsequent pure-Python univariate fits were additional work with no separate reliable timing. The archived replay regenerates the univariate denominators from the black box, factors their monic polynomials modulo the probe prime, matches shifted poles to multivariate factors, then checks all word/row denominator powers and numerator degrees.

| Work per mask | Probe count | 94 | 158 |
|---|---:|---:|---:|
| Fresh coordinate-line rational reconstruction and factorization | 6 × 128, including 8 held out per line | 14.14 | 14.43 |
| Shifted-line factor fits, producer clean replay | 48 × 110 | 42.87 | 41.34 |
| Separate $h$ polynomiality and degree survey | 60 | 8.09 | 5.93 |
| Per-entry LCM and numerator-degree checks at fixed $h$ | 1,400 on 11 directions | 35.00 | 28.14 |

The portable replay records fresh timings for all four stages, including the shifted-line fits (56.03 / 36.58 s in the initial archive run). The separate simultaneous $(h,x,\epsilon)$ control uses 192 fit plus 8 held-out points in a fresh field. The two fixed-$h$ joint directions cannot by themselves determine a seven-variable total degree. [Coordinate factorization](discover_axes.py) · [Factor matching](factorfit.py) · [Degree checks](cert.py) · [Seven-variable line](algebra.py)

| Dense grid per prime | Rank ≤ 1, 94 | Rank ≤ 1, 158 | Rank ≤ 2, 94 | Rank ≤ 2, 158 |
|---|---:|---:|---:|---:|
| Points | 42,240 | 16,128 | 787,968 | 336,960 |
| Retained entries | 312 | 265 | 1,084 | 947 |
| Primes, fit + holdout | 4 + 2 | 4 + 2 | 3 + 2 | 3 + 2 |

At rank two the ten production tasks used ten processes for each grid's batched Laporta probes. A single int64 tensor of retained coefficient values occupies 6.36 / 2.38 GiB at rank two, before temporaries. Denominator application and interpolation run in the task's main process. Timings are for all nonzero entries together. The last column takes the median of the total for each individual prime.

| Native mask | Median probes | Median denominators | Median interpolation | Median degree checks | Median per-prime stage total |
|---:|---:|---:|---:|---:|---:|
| 94 | 402.02 | 783.21 | 1,040.16 | 14.59 | 2,288.13 s (38.14 min) |
| 158 | 130.92 | 288.16 | 517.97 | 4.54 | 949.43 s (15.82 min) |

Summing the recorded four stages for all ten tasks gives 16,148.57 s (4.49 task-wall-hours). A serial schedule of those same measured tasks would sum their durations, with process startup and output I/O additional. The production tasks overlapped. First logged probe completion minus its duration to final used residue-file write gives approximately 86.5 min, 00:59:12–02:25:43 UTC on Dec 9. This is an inferred filesystem/log window. Retry logs exist, and a separate fresh rank-two dense run has no timing in this release. [Per-prime records and aggregation](data/benchmarks.json)

The rank-one clean producer replay ran prime tasks sequentially with eight probe processes per task. Single-prime process wall ranges were 28.90–40.73 s for 94 and 10.76–17.90 s for 158. A one-versus-eight comparison in the portable code used the same grid, chunk size 3,000 and prime 2147483629. The one- and eight-process residue arrays have identical primitive hashes. The sampler alone gained 6.07× / 6.41×, while the sum of measured stages gained 3.87× / 5.47×. Contention and the single-process stages affect scaling. The following sums exclude process startup and final serialization. [Residue hashes](data/inventory.json)

| Native mask | Probes, one / eight | Sum of phases, one / eight |
|---:|---:|---:|
| 94 | 175.09 / 28.86 | 181.80 / 46.93 |
| 158 | 55.38 / 8.63 | 57.93 / 10.60 |

CRT/Wang lift, exact comparisons on both withheld primes, and serialization took 2.30 / 1.05 s for rank one in the historical clean replay. A fresh release lift from all ten original rank-two residue files took 66.93 / 24.12 s, split into 22.37 / 10.66 s reading residues, 24.41 / 7.22 s in CRT/Wang, and 20.14 / 6.24 s preparing and writing the object. Both compressed rank-two objects matched byte for byte. The inventory pins both the original NPZ digests and typed primitive-array digests. The full dense rank-two driver is available with `--rebuild-rank 2`. [Lift implementation](lift.py) · [Inventory](data/inventory.json)

The historical held-out validation took 39.55 / 19.52 s for rank one in its clean replay and 178.17 / 78.24 s for rank two in production. The historical rank-one end-to-end replay from factor fitting to physical sums took 527.34 s and reused the fixed-chart prerequisites. The initial Git-archive replay reproduced those prerequisites (379.10 s), the new coordinate factorization, all twelve rank-one residues, both lifts, rank-one and rank-two validation, and both stored-bank folds in 1,025.68 s. Its rank-two validation processes took 24.20 / 14.13 s. The final release-source archive completed the full replay in 1,066.51 s. It regenerated the fixed-chart predecessor in 341.49 s, cross-checked the six full-rational support tables in 9.85 s, and ran the independent 61-bit plan, direct two-loop IBPs, pole witnesses and seven-variable line in 59.83 s. The rank-two checks took 29.72 / 14.71 s and the final two-mask fold with stored banks took 24.83 s. [Checks and archived timing scopes](data/benchmarks.json)

## Cost at a new chart

A fixed-$\epsilon$ point returns every $b_{w,r}(h,x,\epsilon)$. A chart restriction returns all $b_{w,r}(\epsilon)$ as exact univariate rational functions. The binary64 event, represented exactly as large dyadic fractions, costs more to specialize in a warm reader than the simple rational chart. Reusing a restriction allows many regulator evaluations and Laurent expansions at the same kinematics.

| Shipped rank-two reader | Cold 94 / 158 | Warm 94 | Warm 158 |
|---|---:|---:|---:|
| One ε, simple rational chart | 8.62 / 2.76 | 0.383–0.388 | 0.157–0.158 |
| One ε, archived 500 GeV rationals | 8.41 / 2.21 | 1.545–1.672 | 0.342 |
| All ε, simple rational chart | 10.54 / 3.07 | 0.513–0.565 | 0.131–0.134 |
| All ε, archived 500 GeV rationals | 7.90 / 2.14 | 1.282–1.300 | 0.289–0.328 |

Cold wall runs from a new interpreter launch to its first complete result, including imports, decompression and object construction. OS file caches can be warm. The two warm calls use the loaded object. The simple chart uses $h=-19/37$, $x=(43/11,-29/7,17/13,-31/19,53/23)$ and $\epsilon=-23/97$. The other chart uses the archived dyadic mass and invariants, and $\epsilon=5/37$. On a separately drawn rational point, warm exact / mod-$p$ evaluations took 0.409 / 0.039 s for 94 and 0.152 / 0.021 s for 158; the per-mask full uncompressed coefficient counts are 1,084 and 947. [Point benchmark source](benchmark_point.py) · [Run details](data/benchmarks.json)

The original producer reader reported 3.36 / 1.28 s for a warm single-ε point with modest denominators. Reviewing that reader at the exact archived 500 GeV rationals gave 13.87–14.27 / 3.04–3.89 s for a single ε. Its new-process simple point cost 13.64 / 6.89 s, and its new-process 500 GeV restriction cost 24.09 / 13.53 s. The shipped reader groups equal kinematic monomials and accumulates scaled integers before exact division. Both implementations specialize the same primitive data. [Original reader controls and timings](data/benchmarks.json)

With the scalar exact Laporta plan already loaded, a **single ε** for the same 124 words took 1.13 / 0.78 s on the simple chart and 1.46 / 0.95 s on the 500 GeV chart. All 580 words cost 1.84 / 1.81 s and 2.89 / 1.94 s on those two charts. The scalar solve can be quicker for a single point, particularly for a cold query. The symbolic object also supplies exact restrictions in ε, per-term kinematic dependence, and evaluations without replaying the inner tensor and Laporta reductions. [Direct pipeline](probe.py) · [Independent benchmark](data/benchmarks.json)

```sh
uv run --no-project --with numpy python -B \
  reduction/five_invariant_94_158/benchmark_point.py /tmp/ttH-five-invariant-point-times.json
```

## Consuming endpoint banks and integrating from a boundary

The historical approximately 36 s rank-two physical check (35.23 s inside the program) included loading both objects, restriction and conversion at 500 GeV, comparison with the archived map, kernel contraction, and both 500 GeV and paper1 folds for both masks. It read already transported T1 values. At 500 GeV, restriction plus conversion cost 13.267 / 3.055 s, kernels 1.656 / 0.935 s, and consuming the existing bank in the final fold 0.050 / 0.072 s. At paper1, setup cost 4.148 / 1.485 s and the raw-word fold 0.477 / 0.517 s. The rank-one clean replay timed the corresponding combined process at 4.83 s. [Fold source](physical.py) · [Historical stage measurements](data/benchmarks.json)

A separate run began with the built `master_bank` executable and the published T1 matrices and boundary values. It generated four fresh physical continuations with one worker. The canonical derivative closure has 38 rows and five weights (0–4). Each physical s4 route starts at the published 28-digit `T1/benchmarks/s4.m` point with threshold-deformation height zero. Each s0 route starts at the 95-digit AMFlow boundary in `T1/boundaries.m`, with positive height $1/8$. The solver checked the destination root sheets, crossing and routing. All 190 complex coefficients per boundary and chart compared to the stored bank within the combined reported errors (760 comparisons). These are endpoint-specific path costs. Compilation and upstream derivation of the published boundary constants are outside them. [Fresh path input, timing and accuracy](data/master-transport.json)

| Destination | Boundary | Fresh preparation | Fresh integration | Accepted charts | Verified digits | Older bank preparation + integration |
|---|---|---:|---:|---:|---:|---:|
| 500 GeV | s4 | 2.413 | 36.611 | 47 | 20 | 1.809 + 24.062 |
| 500 GeV | s0 | 3.739 | 41.249 | 60 | 21 | 3.222 + 28.422 |
| paper1 | s4 | 1.849 | 14.349 | 42 | 20 | 1.411 + 10.385 |
| paper1 | s0 | 3.767 | 7.756 | 56 | 21 | 2.806 + 6.205 |

Process wall for both boundary solves and bank construction was 84.89 s at 500 GeV and 28.52 s at paper1. For a new event the route, thresholds, precision and chosen master derivative closure determine the continuation cost. A new projection also requires graph weights evaluated there. A single fresh evaluation of $b$ or a successful master solve covers only its part of that calculation. [Upstream T1 ancillary archive](https://arxiv.org/src/2312.08131v2) · [Retiming entry point](retime_masters.py)

To rerun these four solves, build the repository example with its documented Symbolica configuration. Supply the `anc` directory from the pinned arXiv source archive. The default symbolic replay requires only the stored endpoint banks.

```sh
cargo build --release --locked --example master_bank
python -B reduction/five_invariant_94_158/retime_masters.py /tmp/ttH-T1-times \
  --master-bank "${CARGO_TARGET_DIR:-target}/release/examples/master_bank" \
  --ancillaries /path/to/2312.08131v2/anc
```

## Cost of extending to higher numerator rank

The remaining 456 words per mask have ranks three through six and 4,100 / 3,635 observed nonzero entries. The measured per-entry bounds imply $929,139,224$ / $436,679,644$ possible integer monomials under the product of the ε and $h$ ranges and the separate two- and three-axis degree simplices. This upper count ignores coordinate caps inside the simplices. Applying them gives $780,573,865$ / $347,670,358$. These are conditional counts for **all** 580 words at the observed degrees. [Degree inputs and per-rank breakdown](data/benchmarks.json)

Rank one fills 32.46% / 26.63% of its own unclipped simplex counts. Rank two fills 28.13% / 21.09%. If the entire sector retained the observed rank-two fill fractions, it would have roughly $2.61\times10^8+0.92\times10^8=3.53\times10^8$ terms. Applying the present combined 5.06 compressed bytes per term would give roughly 1.8 GB. Both estimates depend on the higher-rank sparsity and integer heights. Higher-rank coefficient heights, the required number of lift primes, and end-to-end reconstruction time are unmeasured.

The current dense layout at the measured whole-sector axis maxima would require 45,457,500 / 28,800,000 grid points **per prime**. An int64 grid times the observed entry count would occupy 1,755.74 / 983.19 GiB (1.71 / 0.96 TiB) for just one array, before raw evaluations, axis transforms and other temporaries. An extension can use the public per-entry factors and degree support to investigate sparse or factor-adapted interpolation. [Sparse and dense cost inputs](data/benchmarks.json) · [Coverage](README.md)
