# Reproducing the mask-220 result

From the repository root, use Python 3.11 or later with mpmath. The following commands accept a fresh Git archive. The ordinary replay reads the packaged coefficients, the tracked graph numerators, the two T1 transports and the earlier support ledgers. It uses neither a compiler nor a commercial library.

```sh
uv run --no-project --with mpmath python -B reduction/sector220_rank5/replay.py quick
python -B reduction/sector220_rank5/refit.py --output /tmp/sector220-refit.json.gz
uv run --no-project --with mpmath python -B reduction/sector220_rank5/replay.py full --receipt /tmp/sector220-full.json
uv run --no-project --with mpmath python -B reduction/sector220_rank5/test_release.py
python -B reduction/sector220_rank5/independent_ibp.py --receipt /tmp/sector220-independent.json
```

**Quick** reassembles the 36 signed columns on both boundaries from exact row kernels. It checks projection before/after the 16-spin sum, direct and induced recombination, the old 540-label ledger, the mass and measure conventions, 36 separate weight-five cancellations, and the published fixed-event and paper1 scalar controls. **Refit** uses Chinese remaindering and maximal-quotient rational reconstruction to recover the scalar table from 64 fitted prime images. Three evaluations at a separate prime identify zero and duplicate cells. Two further values at another prime check each reconstructed function. With a `.gz` destination the refitter recreates the compact 500 GeV packet, including its denominator dictionary. [Refitter](refit.py) · [Finite-field images](field-fit.json.gz)

**Full** adds fresh numerator weighting and ordinary triangle elimination, exact Laurent series and direct/induced recombination, all H11 graph and fit controls, the modular and contour tests below, per-word scalar values at both endpoints and the independent full-sector reduction below. The 500 GeV archive uses 13 literal T1 rows. Production sampled its fixed-dimensional evaluations with RustRed and fitted all 6,667 distinct nonzero functions. The public arithmetic refit starts at those saved, normalized finite-field rational functions. Its result must equal the archived Q($\epsilon$) table coefficient by coefficient and compress to identical bytes. The current physical calculation retains 55 significant digits in the complex arrays. The production summary passed 30-digit complex values to the Born normalization, which accounts for differences in the last printed digits of its 35-digit output. [Full replay](replay.py) · [File hashes](files.json) · [Upstream file hashes](source-digests.json)

For scalar use alone, export five available Laurent coefficients **per word**. Their order window starts at each word’s lowest kernel power. The output includes 520 × 5 scalar coefficients per boundary at 500 GeV or 295 × 5 per boundary at the fixed-mass paper1 chart. Both s4 exports reproduce the original producer’s scalar arrays. [Both endpoints’ scalar digests](scalar-digests.json)

```sh
uv run --no-project --with mpmath python -B reduction/sector220_rank5/scalars.py fixed_mass_paper1 /tmp/sector220-paper1-s0.json --source s0
```

## Solver and independent numerical controls

At 500 GeV, v7 selected a rank-930,682 system from 2,577,168 candidate rows and 950,964 columns, accumulating 165,246 selected rows and 84,246 closure pivots. The largest reconstructed numerator/denominator degrees are 8/9, and rational coefficients reach 762 decimal digits. Both production slices used the same prime checkpoints and reproduced identical tables. Two additional primes with three regulators apiece and repeated pivot selection checked all 6,760 cells. The older 257-word table came from a smaller seed box and agrees over the rationals on the whole intersection. [Production and single-chart selection receipts](production.json)

The portable native example is the frozen campaign’s **v8** source with an updated driver comment and Rust formatting. The 76-minute rank-five measurement belongs to **v7**. A v8 rank-zero run independently produced the same full rational vectors on all seven common words. A separate comparison ran each frozen v7/v8 binary against the v7 rank-five table with reversed target order, three fresh primes and two regulators per prime. Each checked 7 × 13 × 6 = 546 cells, taking 2.98 / 2.82 s wall. This comparison exercises the two binaries on that smaller box. [Version hashes, points and subset checks](production.json) · [Current solver source](../examples/sector220_rank5_table.rs)

| Arithmetic or numerical check | Coverage and reused input |
|---|---|
| Python momentum identities | 15,120 maximal-cut IBPs at six field points, each checked on directions T1[47,48]. All thirteen components of all 520 reconstructed rows separately match the saved RustRed vectors, which share the production selection. Top-row projections alone cannot detect an error confined to a lower-sector row. |
| Independent full-sector reduction | A pure-Python Laporta solver shares only file decoding with the release. It rebuilds routing and the literal basis, then reduces 76 words of rank ≤ 2 to all 13 masters at two fresh primes and three rational regulators. Eighty-two further identities among table words check 230 words through rank four on all 13 rows. Rank-five rows are checked on the maximal cut only. The standalone check took 55.0 s in the clean-archive measurement. [Verifier](independent_ibp.py) · [Original review reports](independent.json.gz) |
| Canonical differential equation | A separate 249-word derivative session at 500 GeV gives a 13×13 connection. Removing the principal-root logarithmic derivatives breaks $\epsilon$-factorization. The correct connection divided by $\epsilon$ agrees at three regulators per prime along $d(h,s,t_{13},t_{14},t_{23},t_{24})=(1,2,-1,3,1,-2)$. |
| Physical scalar black box | Independent IBP evaluation on ten words and 50 scalar coefficients per point, at both boundaries of each chart. Its T1 transport values are shared physical input. Comparisons use each reference entry’s intrinsic error allowance, without an added producer tolerance. |
| Direct proper-master controls | Eleven of the thirteen rows, integrated separately through a massless bubble and a one-parameter outer integral, with explicit $+i0$. The replay compares the saved direct values with both transports, for nine powers per row and endpoint. |
| Signed regulator extraction | Six central columns and all three H11 graph controls are evaluated on a 32-node complex $\epsilon$ circle. New and paid words are extracted separately through finite order. This tests the signed series algebra using the same table and masters. |
| Physical and field mutations | The regression suite moves a dot, flips a principal root and a routing sign, changes one word’s row-47 residue, perturbs a CRT holdout, drops a root derivative and separates the packed and quadratic spin-fit terms. |

The independent probes and their numerical limits are recorded with the release. [Physical scalar reference](scalar-controls.json.gz) · [Direct lower-sector reference](lower-master-controls.json.gz) · [Field vectors](field-control.json.gz) · [Regression suite](test_release.py)

## Fresh native regeneration

The optional native path requires the pinned RustRed/Symbolica dependencies and an appropriate local Symbolica environment. Supply the environment through the library’s standard configuration. A rank-zero example tests the path. The rank-five command creates a fresh selection, field evaluations and exact table, then checks the table and both types of field dumps. Use separate output directories per rank or configuration. The runner can reuse completed prime checkpoints inside a matching directory. [Native driver](solver.py) · [Locked dependencies](../Cargo.lock)

```sh
cargo build --release --locked --manifest-path reduction/Cargo.toml --example sector220_rank5_table
sector220_bin="${CARGO_TARGET_DIR:-reduction/target}/release/examples/sector220_rank5_table"
python -B reduction/sector220_rank5/solver.py /tmp/sector220-rank0 --rank 0 --binary "$sector220_bin"
python -B reduction/sector220_rank5/solver.py /tmp/sector220-rank5 --rank 5 --binary "$sector220_bin" --slices 2 --workers 2
```

Manifest generation alone uses the standard library and takes a few seconds:

```sh
python -B reduction/sector220_rank5/solver.py /tmp/sector220-inputs --rank 5 --prepare-only
```

## Measured wall times

| Historical fixed workload | Selection | Reconstruction | Held-out checks, including dump when requested | End to end |
|---|---:|---:|---:|---:|
| v7, 500 GeV, rank ≤ 5, slice 0 | 2,986.86 s | 1,471.30 s | 71.89 s | 4,554.42 s |
| v7, same run, slice 1 | 2,673.46 s | 1,760.37 s | 68.79 s | 4,520.86 s |
| Older 500 GeV, 257 chain labels, rank ≤ 3 | 105.13 s | 560.21 s | 6.76 s | 672.49 s |
| Fixed-mass paper1, 295 scalar words, rank ≤ 3 | 97.93 s | 200.54 s | 6.27 s | 305.16 s |

These four tables were fitted from 64, 64, 54 and 24 training primes, respectively. An earlier campaign receipt listed 23 for paper1; the archived table records 24. All rows are wall-clock observations on a shared 384-core host at the fixed chart named. The solver rows used two slices with two workers each. None of them includes building the native example.

The first two slices overlap in wall time. Sampling used 553 / 658 local regulator evaluations (1,296.55 / 1,564.02 s within reconstruction). The same-session cut dumps took 28.60 / 28.75 s inside the held-out stage. The first 500 GeV physical pass spent 117.58 s combining exact weighted rows, 0.83 s contracting both T1 transports, and 44.66 s on the contour and corner checks. Evaluating all 520 standalone scalar words on one boundary took 4.84 s. [Production stage timings](production.json)

The historical **418.75 s** sequential replay reused the rank-five table and field dumps. It rebuilt the 36-column and H11 graph weights in 23.45 / 7.80 s, the manifest and independent identities in 0.70 / 4.80 s, the main and H11 physical results in 188.70 / 58.40 s, checked the independent identities in 133.49 s and evaluated the physical test words in 1.22 s. The historical fresh v8 rank-zero end-to-end path took 42.55 s, including 10.31 s for its table and cut dump and 5.30 s for the derivative session. The public full replay additionally redoes the 64-prime CRT reconstruction and the signed-fit and source controls. From a clean archive, quick / refit / full / tests took 6.9 / 22.4 / 458.5 / 4.0 s wall on a loaded shared host. The full mode includes 49.2 s for the independent full-sector reduction. [Historical fresh/reused stage breakdown](production.json) · [Clean-archive replay timings](timings.json)

The timings apply to this fixed 500 GeV event, the stored scalar table and the stored T1 transports. A new phase-space point needs new native numerators, a new RustRed selection and fit, and new master transports. Those costs are not measured here. The rank-five solve is the closest measured proxy for a fresh fit at one point.

At rank six, two partial modular images survived the stopped run for the 60 open words. Neither slice reached a full fitted table. A restart of that campaign needs another roughly three-hour selection before its next new sample. The number of further primes and the costs of finishing rank six or a full amplitude remain unknown.

**Update, 10 December 2026.** Rank six is finished. The frozen v8 solver resumed from those two primes as a single slice on two CPUs of a free cluster allocation: 72 primes and 1,461 samples in 15:50:47 elapsed, including a 2.35-hour row selection, with a peak memory of 94 GiB. The 580-word table, the measured costs and the checks are in [the rank-six package](../sector220_rank6/README.md). The cost of a full amplitude remains unknown.
