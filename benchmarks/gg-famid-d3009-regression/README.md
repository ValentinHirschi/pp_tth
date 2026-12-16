# famid_portable 1.0.0: portable exact regression for the M0d83a1568c FamId chart

This is a small, deterministic regression. It replays the exact projection of a 548×50 RustRed reduction of the
M0d83a1568c FamId chart (cell `gg-two_loop_born-0`) onto graph D3009 (213 signed words). It also replays three
fresh-prime probes of that reduction.

The replay is **Symbolica arithmetic with Rust orchestration**. Every rational, polynomial and finite-field operation
uses Symbolica (rev 394f6e16, locked): `Rational`, `UnivariatePolynomial<Q>` and `Zp64`. Rust only parses, indexes,
counts, compares and bounds loops. The negative tests also change values only through Symbolica (negation, scaling
and `Zp64` subtraction). `sha2` is used only for integrity and `brotli` only for compression. This replay is
separate from the historical production of the inputs, which was not done with Symbolica alone (see Provenance).

Scope of the result:

- D1314 (548 words) is checked **modularly only**, at the three probes.
- D3009 (213 words) is checked **exactly**, conditionally on the shared inputs.
- It awards no physical, graph or master credit, contains no master values and no physical values, and
  `use_authorized` is always false.

## Data classes

The three classes are kept explicitly separate. `manifest.json` records the class of each file, and the verifier
enforces it.

| class | files | content |
|---|---|---|
| public reference | `reference.json` | D3009 `R_r = i P_r(eps)/Q_r(eps)` for the 23 active masters, the 94-vector union header, the 71 structural zeros (their complement), the challenges, and the Laurent depths. This is the historical batch-C reduction. It is disclosed in this package and was known to the participants. It is not blind and not independent. |
| shared input | `event.json`, `chart.json`, `signed.json.br` | The archived500 binary64 event and Gram matrix (m_t = 1 units). The 11 FamId lines R1..R11 and the source string. The stable IDs and powers of D3009 and D1314. Both signed Born sidecars: D1314 has 548 words at ordinals 0..547; D3009 has 213 words with their parent ordinals. |
| fresh independent | `rr.json.br`, `probes.json.br` | The RustRed `scaling_pilot_v3` (af92d53d) 548×50 reduction, exact in d. Three fresh-prime probes (prime indices 1301–1303, explicit d, 548×50 residues each). These are independent on the reduction side only. |

Independence is **procedural** and limited to the reduction side. The reference lane and the candidate lane share
the event, the chart and both Born sidecars. A common error in those inputs (exporter, phase, chart or scale) would
therefore pass both lanes. The candidate uses the same solver selection and the same linear map as the earlier
production, and there is no independent D1314 oracle.

## Trust model: verify the package hashes first

In release mode (the CLI), the following must equal **compiled pins**; there is no override flag:

- the manifest `content_sha256`;
- the decoded SHA-256 of all six data files;
- the RR coefficient digest that `famid_pack` recorded from the pinned parent reduction.

The verifier also compares the immutable context with compiled values: the manifest header, the conventions, the
provenance, the probe tuples, the chart line table, both signed inputs and the union header. A mismatch fails
closed.

These pins are compiled from this same package. Someone who can edit the package can also edit them. Before a
replay, check the SHA-256 of every file against an inclusion index obtained **independently** of the package. The
semantic claims below hold only for the bytes that the trusted index names.

## What the verifier checks

The original criteria are in `00_criteria_freeze.json`, which is unchanged. Corrections are in the dated log at the
end of this file.

The exit code is the lowest failing code. The integrity and strict-manifest checks stop at the first failure. All
later layers run and report their failures. A layer whose inputs failed is reported in `layers_skipped`, with the
reason; a skipped layer is not a pass. Value-level findings in the signed sidecars do not stop the semantic layers.
Later layers depend on their prerequisites parsing successfully.

| code | check |
|---|---|
| 10 | Bounded, symlink-free reads (manifest ≤ 64 KiB, each file ≤ 8 MiB, decoded ≤ 24 MiB, ≤ 16 entries). The file set is exact. Raw and decoded SHA-256 match the manifest. The manifest `content_sha256` is the hash of its compact, sorted, ASCII JSON without that field. The seal, the six decoded digests and the RR coefficient digest equal the input pins. The self-declared RR digest must also recompute, but on its own it is not an authentication. |
| 20 | Strict JSON: no duplicate keys, exact key sets everywhere (including the manifest), canonical rationals in lowest terms (the Symbolica normal form must spell the literal exactly), missing labels refused. The compiled title, `not_included`, `expected` block and the 12 provenance sources must match, in order. The reference class note, phase convention, R digest, union header digest (all 94 vectors, including the 44 absent ones), challenges and depths must match. The RR and probe producer claims and parent digests must match. The probe tuples `(label, prime_index, prime, d)` must equal the compiled ordered tuples before any finite field is built; a duplicate, swap or altered tuple fails here. |
| 21 | Event. The units, all six conventions (family, reduction, **phase**, dimension, Gram formula, rounding) and the public sources must equal the compiled context. Zero m_t, zero mH² or zero s12 are refused before any ulp or division. The 6 invariants and m_t must be binary64 values: zero, or \|x\| < 2^1024 with a 53-bit significand, or on the 2^-1074 grid for subnormals. All loops are bounded. m_t is the nearest binary64 to 1733/10. s12 = 16·mH² exactly. mH² and s12 are each within 2 ulp of (125, 500 GeV)²/m_t². The 4×4 Gram matrix recomputed from the `src/exact/point.rs` formulas equals the bundled Gram and the `gram(...)` terms in the source. |
| 22 | Chart. Line coefficients and masses equal the compiled FamId line table. Rendered lines equal the bundled expressions and the source `prop(...)` terms, in order. Template powers are 1×8 then 0×3. The source `gram(...)` covers each of the 10 unordered pairs exactly once. Stable IDs and powers are checked. |
| 30 / 35 | Signed sidecars. Words equal the parent targets at their ordinals, and ordinals strictly increase. Entry counts are 1346/298 (D1314) and 511/128 (D3009). The convention text and both `source_sha256` values equal the compiled context. The D3009 words and triples are digest-bound to the reference (980cc5d5), and the D1314 words and triples to a compiled parent digest (2357bec6), so a parent Born sign change is caught. 62 selected words have ISP tails. A missing row or missing probe fails with 35. |
| 40 | RR shape is 548×50. Distinctness holds **within** the master list and **within** the target list. 30 vectors appear in both lists, which is allowed. Masters have zero ISP tails. 167 parent targets have nonzero (negative) ISP tails. Each of the 50 masters binds to exactly one union vector (alias binding). |
| 80 | 82,200 cell checks: `num(d)/den(d) mod p == residue` for every cell at all 3 probes, with no poles and no bad reduction. The shifted-d control must detect a change for each probe. |
| 81 | Modular projections for each probe, with eps = (4−d)/2. For D1314 (50 masters) and D3009, the projection from the RR equals the projection from the residues. The D3009 projection also equals the reference P/Q (or 0) on all 50 columns. |
| 45 / 50 / 55 | Exact D3009 sums in Q(eps). Outside-basis (45) is unreachable here, because binding already fails with 40. Leakage onto structural zeros fails with 50. A missing active master fails with 55. |
| 60–74 | For each of the 23 masters: valuation; tier 0 (`P_c·Q_ref − P_ref·Q_c = 0`); tier 1 at 4 eps points; tier 2 at 4 primes × 2 eps, where bad reduction fails; Laurent window H4 (orders up to 4) and, separately, H5 (order 5). H4 and H5 share one truncated expansion and one witness, `Q·T ≡ P mod eps^K`, through order 5. |

Expected result: PASS, with 82,200 of 82,200 cells; 23 of 23 on every tier; 23 active, 27 present-zero and 44
absent masters (71 structural zeros); 167 targets with ISP tails, 62 of them selected by D3009; 30 master–target
overlaps.

These checks corroborate the projected identity. They are not independent proofs: there is no all-cell IBP proof,
no exact D1314 result and no independent prime certification.

## Build and run

The commands run from the package root, the directory that contains `Cargo.toml`. You need:

- a Rust toolchain compatible with the locked dependencies;
- the native build requirements of `gmp-mpfr-sys`;
- a populated offline Cargo cache, holding the crates.io crates in `Cargo.lock` and Symbolica git rev `394f6e16`;
- a licensed Symbolica environment, with `SYMBOLICA_LICENSE` set in the environment.

No path dependency and no producer input is needed to verify or test.

```
umask 077
export CARGO_TARGET_DIR="$HOME/famid-portable-target"     # any private directory; leave CARGO_BUILD_BUILD_DIR unchanged
test -n "${SYMBOLICA_LICENSE:-}" || { echo "licence missing" >&2; exit 97; }
sha256sum -c TRUSTED.sha256                                # trusted hashes, obtained independently of this package
cargo build --release --offline --locked -j3 --bins
"$CARGO_TARGET_DIR/release/famid_portable" verify fixture --out "$HOME/famid-portable-report.json"
cargo test --release --offline --locked -j3 -- --test-threads=3
```

- `verify` exits with code 0 on PASS. `--out` is created exclusively with mode 0600 and never overwrites an existing
  file; an existing path is refused with code 2.
- There are 41 tests. The positive test runs with the compiled release pins and asserts every count above.
- Each mutation is applied in Rust, re-encoded, re-sealed and **re-pinned**: the test supplies pins recomputed from
  the mutated files. It must then be caught by its named deeper layer. One separate test shows that the compiled
  release pins refuse the same resealed bytes at code 10. The mutations cover:
  - event: a Gram entry moved by 1 ulp; m_t changed; invariants swapped; the source Gram changed; zero m_t; zero
    mH² and s12 (refused, no hang); a non-lowest-terms literal; a duplicate key;
  - conventions (actual changes, not syntax): the phase without the factor i, an FDH dimension scheme, the units,
    the signed convention, the reference phase; a global phase π (all D3009 Born entries negated);
  - chart: lines swapped; a consistent coefficient and expression change; a coordinated coefficient, expression and
    source `prop(...)` substitution; a repeated Gram pair; a missing label; a template power; a stable ID; D1314
    powers;
  - signed: a sign flip; Born ×2; words swapped; triples swapped; a missing row; a parent (D1314) Born sign; a
    parent source digest; an extra key; an ordinal shift. An imaginary marker inside a rational q-string is a
    **syntax rejection only**, because the schema cannot express a real entry;
  - RR, with probe residues recomputed so code 80 stays green: a cell ×2, a cell sign flip, rows swapped, a
    zero-leak (50), a missing active (55); an injected pole and a bad reduction (80); alias, outside-union and
    missing-row cases; a changed parent digest or producer revision;
  - a stale-residue cell, which must fail with 80;
  - Laurent discrimination:
    - eps^6 fails tiers 0/1/2 but passes H4 and H5;
    - eps^5 fails the exact and modular tiers, and among the Laurent windows only H5;
    - eps^4 fails the tiers and H4 but not H5;
    - eps^−8 fails the valuation check;
  - probes: a d change; a residue decremented in `Zp64`; a missing label; swapped primes, swapped tuples, a
    duplicated tuple, a prime index or label change, a non-lowest-terms d (all 20, before any field); a missing
    probe (35); a producer claim;
  - reference tampering; an absent union vector altered; manifest extra key, title, provenance and expected block;
  - integrity without re-hash: a flipped byte, a missing file, an extra file; a brotli decompression bomb; an
    oversize file; symlinked entries;
  - the CLI refuses an existing `--out` file (unchanged afterwards) and bad usage.
- `famid_pack` regenerates the fixture from the pinned producer and reference files. It is for maintainers only, and
  the inputs are not redistributed. Each of the 12 raw inputs is checked against a non-empty compiled SHA-256 pin.
  This includes the public `src/exact/point.rs`, pinned to its digest at the base revision. The pins must equal the
  verifier's provenance list. The output is byte-identical at quality 11.

## Source pins (generic labels; full list in `manifest.json` `sources`)

| label | sha256 |
|---|---|
| repo `benchmarks/oracle/native_planar/events.json` (archived) | e3412ca2d8e98efd17d54cae001f4af49a84226a689115e2333bea05acf498ca |
| repo `src/exact/point.rs` (`ExactPoint::archived`, `gram`) | c05182b969c67ff7a1539cd4dd8450d9bd2bea9e8aab5463db087630fcf08d24 |
| producer union manifest (chart source, probe d) | 6b0adcd964c2a6ebb5a3d86c147eb68827e80affcc2bab9875e6afb65e32e34d |
| producer native bind | 41b8a106fee82792a921f6e5b5caf196b4a76704f2ef31301fca8b5aa02a3b83 |
| historical D3009 family file | f07d67cda75631506733811d7e3c71a3b2324a2ef6520ead18490832640ec075 |
| historical D3009 / D1314 graphs metadata | 10f86252c1604d875b58d450c67640688cc4fa3a2f039500f3109ff16124c65e / 90b856fcc2ed063f87c1f57d0599a7073fe8523ea176df1cb942362a7dad793d |
| D3009 reference coefficient manifest | 4c98993be762d70d6ac132b78f557093e6de55960b3f3872c650fa88cc56088e |
| batch-C union descriptor (leading masters header only) | 7a5f889455ebd920adb997b8de4fb19bcf63e23e6aeaf16e53436d8c8da9f022 |
| signed Born sidecars | d80fb08581b9ed101ff614b66b1343f43624cb52dc9cb8aa0d5f53b924a2d2fe |
| RustRed FF 548×50 / probes | f68fd256dbe7859e93a81da9e20f2eb31c85f06cd26b8d2bc36815448496db0d / 44eab26ae206119f93f3b9ab735903e1a33dda089bc726db6d15231809ed4379 |

## Provenance and redistribution of the included arrays

No licence is granted or implied by this package, and no redistribution right is assumed. The project rights holders
must confirm the rights before any publication. The public graph evidence alone does not establish that these
literal arrays were published before, or that they may be redistributed.

| file | origin |
|---|---|
| `event.json` | Copied from this project's repository (`benchmarks/oracle/native_planar/events.json`, archived event) at base revision b6b4b4e2. The Gram formulas are from `src/exact/point.rs` at the same revision. Both are anchored by the digests above. The public visibility of the repository was not verified here. |
| `chart.json` | Generated internally by the project's FamId chart tooling: lines, source string, and graph IDs and powers taken from historical project metadata. |
| `signed.json.br` | Generated internally: Born-projected coefficients from the project's exporter, with sources digest-pinned. |
| `reference.json` | Generated internally: the historical batch-C D3009 reduction produced by the project with a historical adapter, not with Symbolica alone. It is disclosed here and was known to the participants. |
| `rr.json.br`, `probes.json.br` | Generated internally by running the third-party RustRed solver (git rev af92d53d, a dependency of the project, not bundled) on project inputs. The arrays are project output, not copied third-party data. |
| `Cargo.lock` dependencies | Third-party crates (Symbolica, serde_json, sha2, brotli, and their transitive dependencies) are referenced, not bundled. Their own licences apply. Symbolica requires its own licence to run. |

No array in the fixture is copied from a third-party publication. The only exact public anchors are the two
repository files at the base revision.

## Limitations

- The reference is historical and disclosed, and the inputs are shared by both lanes. Independence is procedural and
  limited to the reduction side. A common error in sign, phase, scale, event or chart can pass in both lanes.
- D1314 is checked only modularly (RR against the probes, plus the digest binding of its signed words). There is no
  exact D1314 reference and no IBP proof. D3009 is exact only conditionally on the shared inputs.
- The event is checked as binary64 rationals plus the Gram formulas. It was not regenerated independently.
- The producer binaries were not rebuilt, and the chronology of the historical evidence is not independently
  verified. Exit code 45 cannot be reached, because RR masters outside the union already fail with 40.
- A phase factor i cannot be expressed in the rational q-string schema. It is controlled through the compiled
  convention texts and through digest bindings, not through a value-level real/imaginary check.
- No master values, contraction, precision, uncertainty or physical sign checks are included. No physical, graph or
  master credit.

## Corrective log

### 2026-12-16 (supersedes the contract text above where it differs; `00_criteria_freeze.json` is kept unchanged)

An independent static audit withheld the first version. The following corrections were frozen before any source
edit and are applied in this version. The seven fixture files are byte-identical to the first version.

1. **E6 contract.** "Last three entries zero" applies to the RR **masters** only. 167 parent targets, including 62
   words selected by D3009, have nonzero ISP tails; negative powers are valid. Distinctness holds within each list,
   and 30 master–target overlaps are allowed. All four counts are now enforced and reported.
2. **E7 probes.** The exact ordered `(label, prime_index, prime, d)` tuples are bound before any finite field is
   constructed. Omission fails with 35; a duplicate, swap or alteration fails with 20.
3. **Gram coverage.** The source `gram(...)` terms must cover each of the 10 unordered pairs exactly once.
4. **Strict schema and source binding.** The manifest is checked for exact keys, the compiled header and
   provenance. The event conventions (including phase), the signed convention and source digests, the reference class
   and phase, the RR and probe producer claims and parents, the union header (including the absent vectors), the
   D1314 signed words and triples (the parent Born sign) and the chart line table are all compared with compiled
   context. In release mode the manifest seal, the decoded digests and the RR coefficient digest are compiled pins
   that fail closed. Tests re-pin so that mutations reach the deeper layers.
5. **Robustness.** Reads are bounded, brotli output is bounded, symlinks are refused, zero guards run before
   ulp/division, the binary64 exponent range (subnormals included) is checked with bounded loops, a zero P/Q does not
   panic, and rationals must be in lowest terms. Skipped layers are reported with their reason, and the shared H4/H5
   witness is reported.
6. **Packer.** The `src/exact/point.rs` pin is now set (c05182b9…). Every input is compared, and the pins must equal
   the verifier's provenance.
7. **Tests.** Residue and sign corruption now use Symbolica arithmetic, not native integer arithmetic. The
   "real phase" case is now described as the syntax rejection it is. Actual convention and phase changes, a global
   phase π, a parent Born sign, an absent union vector, a coordinated chart substitution, a repeated Gram pair, an
   injected pole, a bad reduction, duplicate and extra keys, a zero event, the H4 boundary, bounded reads, symlinks
   and CLI output refusal were added (27 → 41 tests).
8. **Documentation.** The replay is described as Symbolica arithmetic with Rust orchestration, separate from the
   historical production. The scope of the historical evidence, the procedural independence, the trust model, the
   provenance and rights of the arrays, the ISP tails, the D1314-modular / D3009-exact-conditional scope and the
   absence of credit are stated explicitly. The earlier statement that order-five injection fails "H5 only" is
   corrected: it fails the exact and modular tiers, and only H5 among the Laurent windows.
