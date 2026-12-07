# Finite-field one-loop ttH reductions

This workspace compiles RustRed at `af92d53d7db0a6c53e1b14c98bbce10569c8edd4` and its matching Symbolica at `394f6e16d97823ac3920e95a5537741a26622dcd`. The dependency graph is recorded in Cargo.lock. The amplitude workspace can consume the fitted rational functions through JSON.

## Integral families and conventions

The propagators are `D_i=(k+r_i)^2-m_i^2+i0`. A vector of integer powers denotes the scalar integral of the inverse propagator product with measure `d^d k/(i π^(d/2))`. All squared invariants and masses are in units of mt². Dimension d remains an independent sample coordinate. The simple bubble has massless propagators with shifts 0 and p1+p2.

The multiscale families come from generated gg graph D099, stable ID `e45e8e7ec872053898337745462053ed`. Its propagator order is native edges 9, 8, 7, 5, 6, or canonical family slots 0, 2, 4, 1, 3. The native loop is −k+p1−pt. The signed external cycle is (+pt, −p1, +pH, −p2, +ptbar).

| Slot | Shift | Mass² |
| --- | --- | ---: |
| 0 | 0 | 0 |
| 1 | pt | 1 |
| 2 | pt−p1 | 1 |
| 3 | p2−ptbar | 1 |
| 4 | −ptbar | 1 |

The box retains slots 1,2,3,4 and shifts its first remaining chord to zero. Its chart is `[d,s,a,b]`, with s=2p1·p2, a=2p1·pH and b=2p2·pH. The triangle retains slots 0,2,3. Its chart is `[d,a,b]`, where u=pt−p1, v=p2−ptbar, a=u², b=v² and (v−u)²=h. The pentagon chart is `[d,s,x13,x14,x23,x24]` with xij=2pi·pj. For each massive outgoing leg, tij=1−xij. The constructors accept rational h=mH²/mt². The published rational phase-space comparison uses 12/23. The physical triangle transport connection uses 1562500/3003289.

## Numerical reductions and index rules

RustRed selects ordinary Laporta IBP rows once using its sector-box engine. For every new prime and point, `probe_explicit_zp` constructs those rows over the prime field from the unreduced family, eliminates them and returns the entire target-by-master table. `rational_table` accepts exact Symbolica rationals and optionally repeats pivot selection independently at that point. Identity routing retains distinct lower-sector labels and discards proved scaleless sectors. The second Laporta control projects onto the top sector by making all proper pinches zero through the sector-router API.

The parametric-index lane calls RustRed's `ParametricIbpGenerator` for ordinary identities in unfixed propagator powers. For each point it specializes them into the Symbolica prime field and contracts the rows with k+r_i on each active line. The simultaneous unknowns are I(n+e_j). Lower total powers and pinches form the right-hand sides. The solver caches all solved shifts at a seed. Both the full and maximal-cut comparisons include every requested coefficient in the corresponding basis.

Two exceptional one-loop boundaries occur in the full box and pentagon. For equal masses and null chord separation, a Feynman-parameter shift gives I(a,b)=I_tad(a+b). When a massless line l sees only on-shell neighbours, its chord IBP reads (d−sum(n)−n_l) I(n) = sum over j≠l of n_j I(n−e_l+e_j). The latter lowers n_l in the rank-deficient two- and three-line subsectors. A zero sampled pivot or input denominator reports an error. The bubble projector also requires s≠0 and d≠1, and the generic triangle derivative requires nonsingular external Gram. The tests exercise the bubble singularities and reject a composite modulus. The accepted benchmark samples were all regular.

## Reproducing the comparison

From this directory, build and run the comparison and its independent tests with ordinary Cargo configuration.

```sh
cargo build --locked --offline -j4 --example ibp
flock "/tmp/pp-tth-symbolica-$UID.lock" target/debug/examples/ibp fixtures/ibp-comparison.json
flock "/tmp/pp-tth-symbolica-$UID.lock" cargo test --locked --offline -j4 --test ibp -- --test-threads=1
```

Omit Cargo's offline switch on a first checkout that needs to download the pinned sources. The example samples two published rational physical events at three rational dimensions in two primes, checks all full and cut coefficients between the lanes, and repeats pivot selection for four samples per family. It saves rational coordinates, residues, all sampled columns at those four points, candidate and selected row counts, ranks, and wall times. [Published events](../benchmarks/oracle/published.csv) · [Recorded comparison](fixtures/ibp-comparison.json)

| Family | Full targets × columns | Candidate rows / rank | Full selected rows / index pivots | Median full Laporta / index rules, ms |
| --- | ---: | ---: | ---: | ---: |
| s-channel bubble including six zero pinches | 9 × 1 | 6 / 5 | 2 / 2 | 0.149 / 0.037 |
| D099 triangle | 3 × 6 | 102 / 79 | 14 / 11 | 1.124 / 0.334 |
| D099 box | 4 × 11 | 492 / 354 | 57 / 28 | 2.078 / 0.790 |
| D099 pentagon | 5 × 23 | 1,680 / 1,146 | 128 / 79 | 5.239 / 2.203 |

These measurements use a single RustRed row-generation worker and an unoptimized Rust development build. Each count of columns belongs to the reductions of the stated targets in one labelled family. The pentagon's 23 include separate lower-sector representatives. Constructing a channel basis requires combining additional diagrams and momentum routings and identifying equivalent integrals. For the triangle DE alone the two shifted massive tadpoles coincide, giving five physical basis elements.

The massless vacuum-polarization projector evaluates the d-dimensional transverse quark trace on modular scalar integrals including the scaleless pinches. Its two dotted propagators and the physical derivative dB/ds are sampled alongside that projector. The standalone tests compare all four results to independent expressions and exercise I(3,1), I(2,2), I(1,3), so the same index identities are tested at distinct powers. The `TriangleConnection` module differentiates the propagators and reduces all shifted integrals at each sample. Its matrices are ordered by (a,b), then physical basis row and column in [111,110,101,011,010]. Independent analytic tests verify the four lower-sector derivative rows at fixed h. [IBP tests](tests/ibp.rs) · [Triangle DE fixture](fixtures/triangle-de-reconstruction.json)
