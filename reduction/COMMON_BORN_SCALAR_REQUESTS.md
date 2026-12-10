# Five gluon-fusion graphs on a common scalar basis

At the archived 500 GeV event, four graphs with one light loop and one graph with zero light loops share 925 direct scalar integrals. Projecting all 16 helicities and three ordered colours onto the Born amplitude and adding coefficients within each flavour gives the following bare partial interferences. Each entry sums spins and colours without averaging, uses unit couplings and has units of GeV$^{-2}$. There is one massive top, $\mu=m_t=173.3$ GeV and each integrated coefficient carries the physical phase $-i/[(16\pi^2)^2m_t]$. [Projected weights and scalar kernels](../benchmarks/two-loop-family-sharing-common-born-fixture.json.gz)

| Flavour and graphs | $\epsilon^{-2}$ | $\epsilon^{-1}$ | Finite | Finite with $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|---:|---:|
| $n_\ell^1$, D0934, D0938, D0937, D0939 | $-0.000150345$ | $-0.00413650$ | $-0.0110607$ | $-0.0159362$ |
| $n_\ell^0$, D0496 | $-0.00217960$ | $-0.0207945$ | $-0.0161983$ | $-0.0416566$ |

The subset contains 68 three-line integrals, 851 four-line integrals and six five-line T1 integrals. All five graphs need every request at the same kinematic point. It covers 925 of their 13,434 canonical requests. Contributions induced from higher sectors and the other planar pair D0935/D0936 lie outside this calculation. The direct terms already present in previously integrated graphs overlap with this table. Combining the table with a previous subtotal requires subtracting those terms first. [Census, separate graph results and timings](../benchmarks/two-loop-family-sharing-common-born.json)

The map uses exact rational masses and scalar products at the specified event. Integer loop-momentum transformations and numerator expansion assign requests to a common chart. Each graph's ordered-colour weights are projected with $B_h^\dagger G$ before scalar contraction. The two planar orientations have different colour directions. Their ordered vectors relative to the singlet coefficient are $(42,0,1)$ and $(0,-6/5,1)$. The nonplanar light pair has $(-6,-6,1)$ and D0496 has $(0,0,1)$. Reusing a scalar across the two flavour coefficients preserves their separate weights.

**Checks.** For the recorded inputs, the merged and graph-by-graph contractions agree exactly in rational arithmetic. The scalar values in that calculation are finite-precision physical inputs. The two assembly routes therefore test the projection and sharing. A separate test rebuilds all 925 zero-light weights from the native 16-helicity packet. It propagates the complete difference $c(\epsilon+1)(\epsilon+2)$ between the unconstrained quadratic spin-dimension fit and the affine fit through $D_s=6,8$. The raw finite shift is $-5.49\times10^{-12}$ GeV$^{-2}$, including $+2.90\times10^{-14}$ from $c\epsilon^2$. The recorded planar colour and transport variations sum in absolute value to $5.98\times10^{-13}$ GeV$^{-2}$ for the single-light subset. A common fit error remains unmeasured. This is a new physical subtotal. The T1 part uses published scalar master transports. [Native fit comparison](../benchmarks/verify-two-loop-family-sharing-fit.py)

| One-thread timing at this event | Wall time |
|---|---:|
| Re-evaluate kernels for each graph and contract 4,625 products | 3.38 s |
| Evaluate each kernel once, then contract 1,850 products in two flavour blocks | 0.76 s |
| Read the event's cached exact kernel representations and contract | 0.30 s |
| Full campaign, including all source decoding, graph maps, three-way benchmark and checks | 225 s |

The first three rows give the best of three runs from prepared projected inputs. Re-evaluating the kernels for each graph includes re-reading the scalar tables. With identical in-memory inputs, the 925-request contraction alone took 0.636 s graph by graph and 0.305 s after merging within each flavour. Constructing the registry took 4.8 s and mapping a graph took 6.5–10.6 s at this event. The five-graph result uses existing low-sector reductions and T1 transports. A five-invariant analytic interpolation and a fresh full-amplitude point transport were outside this measurement.

To replay the shared contraction and then the independent native fit test from the project root, run the following commands. Both use the Python standard library.

```sh
python -B -I benchmarks/verify-two-loop-family-sharing-common-born.py
python -B -I benchmarks/verify-two-loop-family-sharing-fit.py
```

## Extending the direct projections to 1,513 integrals

The five graphs have 13,434 distinct canonical requests. Each graph is assigned to a request only when its own projected weight is nonzero. Adding 22 three-line, 440 four-line and 126 five-line requests to the original 925 gives the bare finite results below at the same 500 GeV event. The five-line extension uses existing scalar values obtained from the higher-sector calculation for masks 213 and 87. All weights in this table come directly from the five native graph numerators. [Complete census and graph memberships](../benchmarks/two-loop-family-born-union-extension-census.json.gz)

| Graphs / flavour | Raw finite (GeV$^{-2}$) | Finite with $e^{2\gamma_E\epsilon}$ (GeV$^{-2}$) |
|---|---:|---:|
| Four single-light graphs, per light flavour | $-0.017067081$ | $-0.022503478$ |
| D0496, zero light flavours | $-0.018054741$ | $-0.034578491$ |

The two planar graphs D0934 and D0938 gain $-0.005695327$ GeV$^{-2}$ raw, or $-0.006091985$ GeV$^{-2}$ with the exponential factor, beyond the 925-request result. All nonplanar additions already occur as direct terms in published project subtotals. In particular, 41 four-line requests are used by both planar graphs and D0496, and 29 four-line requests are used only by D0496. The other planar pair D0935/D0936, new kinematic charts and additional scalar kernels remain outside this evaluation. [Per-graph overlaps, signed sums and numerical sensitivities](../benchmarks/two-loop-family-born-union-extension.json)

For 1,513 requests, exact graph-by-graph contraction of identical in-memory kernels took **0.792 s** for 6,560 products. Combining the Born weights took **0.059 s** and contracting the 2,974 remaining products took **0.366 s**. The two separately timed stages sum to **0.426 s**, a factor of **1.86** faster. On the 925-request subset, the corresponding times were 0.524 s and 0.257 s, including 0.043 s for collection. A separate three-run replay timed collection and contraction together from the decoded 1,513-request fixture. Its best times were 0.862 s graph by graph and 0.449 s with sharing, with exactly equal results for each flavour.

With one read of the scalar files and exact conversion, the 1,513-request timings were 1.332 s and 0.902 s. Native source decoding took 31.425 s and colour identification another 6.960 s. The registry, graph mapping and Born projection then took 45.615 s. Starting with decoded inputs and known colours, mapping through contraction took 46.946 s and 46.517 s. Including the initial 38.384 s gives **85.331 s** and **84.901 s** as sums of the measured stages. The complete producer run took 148.11 s in process, including its repeated benchmarks, sensitivity calculations and controls. The scalar inputs were already available. The time to obtain a complete amplitude at a new event is unmeasured.

The two five-line inputs can be checked against their original reductions. The sector-87 table and signed release entered the repository in `efc4396`. The sector-213 table is the byte-identical output of its earlier replay. The verifier checks each digest against the upstream manifest and compares all 1,512 complex coefficients used from those two tables over both boundary transports. [Sector-87 scalar table](fixtures/two-loop-gg-sector87-scalars-500.json.gz) · [Sector-213 scalar table](fixtures/two-loop-gg-sector213-scalars-500.json.gz)

To verify the census, exact merged and separate contractions, overlap with the 925-request result, and sign and labelling controls, run the following command from the project root. The fixture stores the numerical scalar inputs and projected weights as exact rationals for this replay. [Portable input](../benchmarks/two-loop-family-born-union-extension-fixture.json.gz)

```sh
python -B -I benchmarks/verify-two-loop-family-born-union-extension.py --benchmark
```

## Rerunning the exact T1 numerators

The Born-projected numerators of all 131 graphs of the planar family T1 (dashboard family M50201ed2d8) are built exactly in Rust, in `src/exact` and `src/contraction/exact_graph.rs`. Each graph's spin- and colour-summed interference with the Born is evaluated in $\mathbb{F}_p(i)$ at $D_s=6,7,8$ and then interpolated exactly in the T1 propagators and ISPs. The coefficients are lifted to rationals by Chinese remaindering and rational reconstruction. A family table is kept per cell (channel and light-flavour power) and per chart, as integer index vectors with exact coefficients of $\epsilon^0,\epsilon^1,\epsilon^2$. The binary64 fit is used only as a check. Runs need the Symbolica licence wrapper, and `CARGO_TARGET_DIR` must point outside the snapshotted trees.

```sh
B=target/release/examples/t1_exact_numerators   # under CARGO_TARGET_DIR
cargo build --release --example t1_exact_numerators
$B run paper1 OUT 8          # 131 tables, C1, C2, Born Ward, negative controls (6,700 s on 8 threads)
$B cells OUT                 # per-cell family tables from OUT/graphs.json, C1 on each
$B fit paper1 FIT.json 8 --tables OUT/graphs.json   # C3: binary64 fit against the exact tables
$B c4 paper1 C4.json         # C4: one-loop graphs against numerator.rs targets
$B line paper1 tev LINE.json 60 2 D002 D009 D019 D0003   # rational along a line, mod one prime
cargo test --release --test exact_t1                     # 4 tests, about 20 s
cargo test --release --lib exact::
```

POINT is paper1, paper2 or paper3 (Agarwal et al., $m_H^2/m_t^2=12/23$), fresh, archived (the binary64 500 GeV event) or tev (the Buccioni 1 TeV anchor). At paper1 the tables need 8 primes, plus one stability prime and one verification prime. At fresh, the small-denominator point within 0.5% of the archived 500 GeV event, they need 7 primes plus the same two, with the same request support. At the archived binary64 event, the stage-2 graphs need 22 primes, plus the same two. The milestone record `t1-family-exact-numerators.json` lists the measurements and the outputs.

**Normalisation.** Each family file's `convention` string states it: $C_a$ is the Born interference in top-mass units, with the Born and the numerator both evaluated at $m_t=1$. The stage-1 and stage-2 `out/requests` coefficients of the grouped T1 reduction equal $C_a/\mathrm{binary64}(m_t/\mathrm{GeV})$, that is $C_a/173.3$. At the archived event the ratio agrees with $173.3$ to better than $10^{-10}$ relative on every large word of D009, D010, D011, D019 and D0948. Exact tables used in stage 2 must therefore be divided by $173.3$ first. Until that swap is done and tested, the stage-2 normalisation of these tables has not been validated.

**Charts and embeddings.** The `bank` chart swaps only $p_t\leftrightarrow p_{\bar t}$ in the published T1 lines. This is not the published $Z$ symmetry, which also swaps the beams. The bank integrals are T1 evaluated at $(t_{13}\leftrightarrow t_{14},\,t_{23}\leftrightarrow t_{24})$. A graph with fewer than eight distinct lines is placed by the first embedding found in its chart. That embedding need not match the one the stage-2 membership chose for the same sector. D002 and D006 ($q\bar q$, $n_\ell^0$) are embedded differently, and the independent review counted 47 of their 132 exact words missing from the stage-2 request files. A word-by-word comparison or swap must use one embedding on both sides, or flag the words it does not cover.

**Checks and threads.** The per-graph C1 always evaluates its first sample at $D_s=9$, a spin dimension the construction does not use. The other samples are drawn from $D_s=6,\dots,9$. The exact sampler and `fit` use at most eight threads, and a larger THREADS value is reduced to 8 without a warning.
