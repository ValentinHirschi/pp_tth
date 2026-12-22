# Finite-field one-loop ttH reductions

This workspace compiles RustRed at `e2ceeafd82a229bad782b58938d5c75f50198ef8` and Symbolica at `b03bee306b8374b6be81ad4c18dd3bb980bd1586` from its official [community branch](../SYMBOLICA.md). The dependency graph is recorded in Cargo.lock. The amplitude workspace can consume the fitted rational functions through JSON.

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
flock "/tmp/pp-tth-symbolica-$UID.lock" target/debug/examples/ibp ../data/reductions/ibp-comparison.json
flock "/tmp/pp-tth-symbolica-$UID.lock" cargo test --locked --offline -j4 --test ibp -- --test-threads=1
```

Omit Cargo's offline switch on a first checkout that needs to download the pinned sources. The example samples two published rational physical events at three rational dimensions in two primes, checks all full and cut coefficients between the lanes, and repeats pivot selection for four samples per family. It saves rational coordinates, residues, all sampled columns at those four points, candidate and selected row counts, ranks, and wall times. [Published events](../benchmarks/oracle/published.csv) · [Recorded comparison](../data/reductions/ibp-comparison.json)

| Family | Full targets × columns | Candidate rows / rank | Full selected rows / index pivots | Median full Laporta / index rules, ms |
| --- | ---: | ---: | ---: | ---: |
| s-channel bubble including six zero pinches | 9 × 1 | 6 / 5 | 2 / 2 | 0.149 / 0.037 |
| D099 triangle | 3 × 6 | 102 / 79 | 14 / 11 | 1.124 / 0.334 |
| D099 box | 4 × 11 | 492 / 354 | 57 / 28 | 2.078 / 0.790 |
| D099 pentagon | 5 × 23 | 1,680 / 1,146 | 128 / 79 | 5.239 / 2.203 |

These measurements use a single RustRed row-generation worker and an unoptimized Rust development build. Each count of columns belongs to the reductions of the stated targets in one labelled family. The pentagon's 23 include separate lower-sector representatives. Constructing a channel basis requires combining additional diagrams and momentum routings and identifying equivalent integrals. For the triangle DE alone the two shifted massive tadpoles coincide, giving five physical basis elements.

The massless vacuum-polarization projector evaluates the d-dimensional transverse quark trace on modular scalar integrals including the scaleless pinches. Its two dotted propagators and the physical derivative dB/ds are sampled alongside that projector. The standalone tests compare all four results to independent expressions and exercise I(3,1), I(2,2), I(1,3), so the same index identities are tested at distinct powers. The `TriangleConnection` module differentiates the propagators and reduces all shifted integrals at each sample. Its matrices are ordered by (a,b), then physical basis row and column in [111,110,101,011,010]. Independent analytic tests verify the four lower-sector derivative rows at fixed h. [IBP tests](tests/ibp.rs) · [Triangle DE fixture](../data/reductions/triangle-de-reconstruction.json)

An independent Feynman-parameter check integrates the scalar triangle and its two derivatives directly by 64-point Gauss–Legendre quadrature on each parameter. It compares the products of the fitted top differential rows with the numerical masters at six spacelike points for d=5/2 and 7/2. The largest absolute difference was 1.5e-15. Run `cargo run --locked --offline -j4 --example triangle_quadrature -- ../data/reductions/triangle-de-reconstruction.json`. [Quadrature values](fixtures/triangle-quadrature.json)

## Complete native numerator support

The routed probe builds the actual HEPKit denominators in physical slot order. It completes their independent loop products with K²,2K·p1,2K·p2,2K·pt,2K·ptbar in the same exact rank order as the native numerator projector. It accepts signed powers, keeps ISPs in separate slots, and sets the seed-box rank and dot limits from the demand.

The committed bank covers all 81 distinct routed families of the 164 gg and 39 q-qbar graphs. Across families these supply 3,049 distinct open-numerator targets. Scalar, dotted and signed stress controls raise the total to 3,486. Two prime fields and two rational physical events give 13,944 checked rows and 195,368 coefficients before channel-basis equivalences. At four family/event/prime combinations a generic selected minor vanished. RustRed regenerated its modular selection from the original, point-specialized propagators and Gram matrix at exactly the requested dimensions, masses, kinematics and primes. All four retained the generic basis. The full raw bank stores target powers, master powers, graph identities, rational coordinates, field images and measured residues. A separate rank envelope tests all 8,638 distinct family targets induced by unrestricted scalar monomials through the number of physical propagators. [Native projected targets](../benchmarks/numerator-targets.jsonl) · [Complete numerical bank](fixtures/routed-numerator-bank.json) · [Campaign metrics](fixtures/routed-numerator-metrics.json)

From the process workspace, reproduce the two campaigns with the following shell commands. The generator and reducers execute native Rust code. Cargo's locked sources are available online for fresh checkouts.

```sh
mkdir -p checks/routed
cargo run --locked --offline -j4 --example family_inventory -- both --routes --verify-routings --output checks/routed/families.json
cargo build --locked --offline --release --manifest-path reduction/Cargo.toml -j4 --example routed_probe --example routed_report
probe=reduction/target/release/examples/routed_probe
"$probe" checks/routed/families.json list > checks/routed/family-list.tsv
while read -r index physical_slots graph_count first_graph; do
  flock "/tmp/pp-tth-symbolica-$UID.lock" "$probe" checks/routed/families.json "$index" benchmarks/numerator-targets.jsonl "checks/routed/actual-$index.json"
  flock "/tmp/pp-tth-symbolica-$UID.lock" "$probe" checks/routed/families.json "$index" envelope "checks/routed/envelope-$index.json"
done < checks/routed/family-list.tsv
reduction/target/release/examples/routed_report checks/routed checks/routed/bank.json checks/routed/metrics.json --release reduction/fixtures/routed-numerator-bank.json
```

The separate channel-wide covariant tensor and parametric-index reduction compares each local master and every one of the 13,944 target rows in a common scalar basis. The unoptimized Laporta probes took 11.136 seconds in total after 22.226 seconds of setup. The independent reduction and local-column projection took 2.492 seconds. For the four dotted-sector comparisons in the optimized build, full Laporta and index-rule median milliseconds were 0.047 and 0.007 for the bubble, 0.083 and 0.025 for the triangle, 0.222 and 0.084 for the box, and 0.597 and 0.301 for the pentagon. [Optimized dotted-sector data](fixtures/ibp-comparison-release.json)

The closed-top qq triangle takes a=s, b=u, (q1−q2)²=h and three equal internal masses. It shares the two-coordinate physical basis and merges all three translated one-mass tadpoles. The fitted top row agrees with direct differentiated Feynman-parameter quadrature at six spacelike points to 7.53×10⁻¹⁶ in absolute value. Run `cargo run --locked --offline --example triangle_quadrature -- --closed-top ../data/reductions/closed-top-triangle-de-reconstruction.json` inside the reduction directory. [Closed-top fit](../data/reductions/closed-top-triangle-de-reconstruction.json) · [Independent integrals](fixtures/closed-top-quadrature.json)


The optimized complete-channel replay gave identical values in every table. Preparing all 81 local selections took 2.288 seconds in aggregate. The 324 full primary tables took 1.112 seconds, and their independent pivot replays took 1.295 seconds. The independent optimized covariant reduction and local-to-global coefficient validation took 0.225 seconds on the same rows. The twelve five-propagator families accounted for 1,512 of the 3,049 native targets and 0.848 seconds of primary sampling. [Optimized full-channel metrics](fixtures/routed-numerator-release-metrics.json)

## Point-specific production reductions

`point_table` reads the signed target list produced by the numerical helicity projector. It freezes h,s,t13,t14,t23,t24 in the unreduced RustRed family, leaving the dimension free, and samples d=4−2ε over prime fields. RustRed's Newton and Thiele interpolators determine the ε dependence. Their normalized images are lifted with CRT and Wang/MQRR rational reconstruction, using as many primes as the coefficient heights require. Candidate functions are checked at two fresh ε values with a different prime and a new pivot search. Two more unused primes each check three dimension samples across the entire dense table, including zero and shared entries identified in the survey. The first regular dimension in each audit also rebuilds the original IBP rows and reselects the whole pivot structure at that prime. The output logs the maximum rational coefficient height in bits.

The manifest contains `channel`, a `point` object with the exact six `coordinates`, and a `families` array. Each family has `family.propagators`, the five-slot `coordinates` and its ordered `targets`. Integral powers are signed. A coordinate string such as `"7/19"` denotes an exact rational. A JSON floating-point number is converted to its exact binary64 rational. The point hash is BLAKE3 over UTF-8 text beginning with `pp-tth-point-v1` and a newline, followed by the six normalized rationals with a newline after each one. All scalar kinematics are in units of mt².

These commands build the exporter and reconstruct a manifest from the reduction workspace.

```sh
cargo build --release --locked --offline -j4 --example point_table
flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/point_table signed-manifest.json point-table.json
```

The native projector can produce the complete demand at the archived 500 GeV event. Run these commands from the parent `pp_tth` directory to generate the quark manifest, reconstruct it and compare the resulting amplitude weights through the ordinary assembly entry point.

```sh
cargo build --release --locked --offline -j4 --example contract_graph
cargo build --release --locked --offline -j4 --manifest-path reduction/Cargo.toml --example point_table
flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/contract_graph manifest-qq signed-qq.json
flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/point_table signed-qq.json table-qq.json --checkpoints qq-checkpoints
flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/contract_graph table-qq table-qq.json full strict
```

Use `manifest-gg` and `table-gg` with separate files and a separate checkpoint directory for the gluon channel. Strict mode requires every signed target in the selected graph set to resolve through the loaded table.

For a long channel run, pass `--checkpoints DIRECTORY` to save each completed family immediately and resume after interruption. You can also write one family per file using the optional `--family I` and the output name `family-I.json`. Merge those files with `point_table signed-manifest.json point-table.json --merge DIRECTORY`. The merge checks the complete chart, family, target ordering and exporter source digest before publishing the file atomically. Set `--max-primes N` to change the CRT budget. The default ceiling is 256 primes. The output lists each family's actual primes and dimensions sampled, numerical failures and verification totals.

The output schema is `pp-tth-point-reduction-v1`. For each signed integral, the sparse row lists local master indices with dense low-degree-first numerator and denominator coefficients in ε. Coefficients are normalized rational strings. The runtime maps each local master to the fixed channel basis once and combines those columns with the explicitly reconstructed rows. The exact row comparison also checks the canonical master ordering. Turning the resulting helicity weights into an interference additionally uses the master values and their uncertainties.

### Replay the published 500 GeV tables

The two gzip files contain every signed scalar integral requested by the numerical helicity projectors at event 0 in `benchmarks/one-loop-probes.json`. The point identifier is `bb518d4a6c76b899b535ce3a00b7a89e445857c7c63e7c07f0bc861ba85947cc`. Each coefficient is rational in ε at these exact momenta. A new momentum point requires its own table. The multiscale reconstruction examples in this workspace fit several invariant coordinates jointly.

| Channel | Signed targets | Routed families | Nonzero / dense local coefficients | Largest rational coefficient | Largest numerator / denominator degree in ε | Reconstruction | Gzip size |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| qq̄ | 621 | 21 | 1,498 / 5,589 | 955 bits | 2 / 2 | 6.576 s | 151,193 B |
| gg | 4,276 | 81 | 11,156 / 53,818 | 1,182 bits | 3 / 3 | 76.760 s | 1,460,327 B |

The machine-readable point-table-campaign.json records the exact phase-space coordinates, raw and compressed SHA-256 values, and a coefficient-only SHA-256 for comparing new runs with different wall timings. It computes the coefficient digest over compact UTF-8 JSON with sorted object keys, retaining `schema`, `channel`, `variable`, `point_hash`, and each ordered family’s `family`, `coordinates`, `masters` and `rows`.

The `source.project_revision` field records the checkout revision at execution. The separate `source.exporter_digest` records the compiled sampling sources, including working-tree edits. It is BLAKE3 over `src/point_table.rs`, `src/routed.rs`, `src/ibp.rs` and `Cargo.lock` from the reduction workspace, in that order, with a zero byte after each file.

The release runs used up to 32 and 37 training primes respectively. Six independent dimension and prime evaluations checked all local coefficients, including zeros. At the first dimension for each of the two audit primes, a new selection from the complete original IBP system reproduced every row. The quark and gluon checks covered 33,534 and 322,908 entries. Two gluon families reduced entirely to zero. Full ordered local master powers, sample coordinates, rejected counts, source revisions, and per-family timings are inside the tables.

From `pp_tth`, these commands verify the stored SHA-256 digests and replay strict native assembly using the standard Python library for decompression.

```sh
python3 - <<'PYTHON'
import gzip
import hashlib
import json
from pathlib import Path

fixtures = Path("reduction/fixtures")
out = Path("checks/point-tables")
out.mkdir(parents=True, exist_ok=True)
campaign = json.loads((fixtures / "point-table-campaign.json").read_text())
for channel, item in campaign["events"][0]["channels"].items():
    published = item["published"]
    compressed = (fixtures / published["filename"]).read_bytes()
    assert hashlib.sha256(compressed).hexdigest() == published["gzip_sha256"]
    raw = gzip.decompress(compressed)
    assert hashlib.sha256(raw).hexdigest() == published["raw_sha256"]
    (out / f"point-500-{channel}.json").write_bytes(raw)
PYTHON

cargo build --release --locked --offline -j4 --example contract_graph
for channel in qq gg; do
  PP_TTH_POINT_INDEX=0 flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/contract_graph "table-$channel" "checks/point-tables/point-500-$channel.json" full strict
done
```

Each strict replay compares every loaded row in exact Q(ε) after projection onto the common scalar bank and checks the assembled complex colour and helicity weights. The independent warm timings are reported separately from modular fitting and from parsing the portable table. The 21-target D10 light-flavour input and its complete one-master output are also available as `point-500-qq-d10-demand.json` and `point-500-qq-d10-table.json` in `reduction/fixtures`.

At the first 500 GeV event, the strict production comparison used all 39 quark graphs and all 164 gluon graphs. Every exact Q(ε) row agreed, and the assembled complex weights agreed bit for bit. The quark comparison covered 6,336 physical values and 3,168 zeros in the shared third-colour storage slot. All 23,616 gluon values correspond to physical colour components. The timings below start each add with the native graph weights already prepared. The tabulated add includes local-master mapping and assembly in the common channel basis. Both paths cache work as consecutive graph contributions are added at the same event.

| Channel | Ordered global masters | Local master maps | Verified target rows | Physical / stored weights compared | JSON load | Tabulated add | Independent exact add | Exact add / tabulated add |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| qq̄ | 33 | 139 | 621 | 6,336 / 9,504 | 0.04255 s | 0.03087 s | 0.87640 s | 28.4× |
| gg | 82 | 663 | 4,276 | 23,616 / 23,616 | 0.27394 s | 0.28513 s | 15.85765 s | 55.6× |

The one-time reconstruction costs appear in the preceding table. The warm comparison measures scalar reduction and weight assembly; numerator generation and master integration have their own timings.

At this event the public `VirtualProcess::project_at_with_table` and `VirtualProjection::assemble_supplied` entry points also used the portable tables. The OneLOop scalar inputs and the independent MadLoop comparison cover 102 complex bare and renormalized Laurent coefficients per channel. The largest absolute difference divided by the corresponding Born normalization was 7.59×10⁻¹³ for qq̄ and 1.94×10⁻¹⁰ for gg. Against a separate exact-recurrence assembly, the largest absolute differences in the spin-summed bare coefficients were 1.89×10⁻²² and 1.08×10⁻¹⁹, respectively. The Born sums agreed exactly. The full-channel comparison, including the scalar input convention and normalization, is stored under `public_virtual_assembly` in [point-table-campaign.json](fixtures/point-table-campaign.json).

### Recompute other physical events

The native manifest and runtime comparison accept `PP_TTH_POINT_INDEX` for each of the five archived events. Event 1 changes the final-state momenta at 500 GeV. Event 3 changes the centre-of-mass energy to 750 GeV. The following loop trains a fresh point-specific table on each independently generated target manifest and compares the fitted rows with exact Q(ε) reduction at those momenta.

```sh
mkdir -p checks/point-tables
for index in 1 3; do
  for channel in qq gg; do
    prefix="checks/point-tables/event-$index-$channel"
    PP_TTH_POINT_INDEX="$index" flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/contract_graph "manifest-$channel" "$prefix-demand.json"
    flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/point_table "$prefix-demand.json" "$prefix-table.json" --checkpoints "$prefix-checkpoints"
    PP_TTH_POINT_INDEX="$index" flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/contract_graph "table-$channel" "$prefix-table.json" full strict
  done
done
```

Both held-out events passed the full native comparison. At each event all 621 quark and 4,276 gluon target rows agreed as exact rational functions in ε, and all 6,336 quark and 23,616 gluon physical complex weights agreed bit for bit. Every requested target used a reconstructed row. The last column counts nonzero target-to-local-master coefficients whose rational function changed relative to the first 500 GeV event.

| Held-out event | Channel | New reconstruction | JSON load | Tabulated add | Independent exact add | Changed coefficients |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Adjacent 500 GeV event | qq̄ | 6.729 s | 0.02764 s | 0.02921 s | 0.84414 s | 1,296 |
| Adjacent 500 GeV event | gg | 75.893 s | 0.28456 s | 0.29749 s | 16.36132 s | 10,138 |
| 750 GeV event | qq̄ | 8.029 s | 0.04128 s | 0.03024 s | 0.86292 s | 1,327 |
| 750 GeV event | gg | 77.619 s | 0.28755 s | 0.31250 s | 16.09960 s | 10,244 |

The three events had identical labelled nonzero support. Each required a separate fit to its own coefficient values. Per-event kinematics, exact support counts, native comparison details, and source and artifact digests are in [point-table-campaign.json](fixtures/point-table-campaign.json).

The connected two-loop closed-fermion controls, index recurrences and replay commands are documented in [TWO_LOOP_NF.md](TWO_LOOP_NF.md).
