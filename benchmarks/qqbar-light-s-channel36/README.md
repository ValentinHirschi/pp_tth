# qqbar-light-s-channel36: 36 bare two-loop n_l s-channel qqbar -> ttH terms at a physical event above threshold

Refused: events at or below the production threshold (2 m_t + m_H)^2, events off shell or without momentum conservation by more
than 1e-12, and events with a Born denominator d_k/s <= 1e-12 (see "Guards"). There is no other limit near an edge of phase
space, and nothing was tested there. Events in one plane with the beams are calculated; only the command `check` fails for them.

A Rust package (HEPKit: Symbolica/Numerica types only) that evaluates 2<B|M_G> for 36 of the 87
bare two-loop n_l^1 qqbar -> ttH diagram IDs, the s-channel subset of three benchmarks in this repository:
qqbar-bridge-partners (12), qqbar-light-gluon-polarization14 (14) and qqbar-incoming-nonabelian (10).
They are evaluated as 24 grouped units (12 unit kinds x 2 Born sides). One exact Born computation and one
grouped evaluation run per event, never a per-graph solve. Orders eps^-4..eps^0 carry the physics. eps^+1
is printed, but no precision claim is made for it.

This is a partial benchmark. It does not compute the other 51 qqbar IDs, the gg channel, |M1|^2, UV or IR
counterterms, or H^(2). It is not a channel total and earns no channel, UV, IR or double-virtual credit.

## Conventions
- Observable: 2<B|M_G>, summed over the 16 four-dimensional helicities and all colours, unaveraged, per
  unit n_l, in GeV^-2. Both Re and Im are reported at every order.
- Scheme: HV, D = 4-2eps, Tr 1 = 4, Feynman gauge with ghosts, bare (no counterterms).
- Couplings: g_s = 1, and a unit Htt vertex |g_Htt| = y_t/sqrt(2) = 1. A literal y_t = 1 would halve every
  value.
- Measure: raw is (mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop; exp = raw x e^{2 gamma_E eps}.
- Branch: (-s-i0)^{-2eps} = s^{-2eps} e^{+2 pi i eps}.
- Parity: the observable is parity even (no gamma5). Handedness is recorded but never used.

The event-dependent inputs are s and the two Born overlaps. This factorization holds only for these 36
s-channel terms.

## Inputs: read from this repository, never from reference results
The production path (`run`, `eval`) reads exactly two analytic coefficient files from the same repository
root, by public relative path. Each is checked against its sha256 at run time:

| relative path | sha256 | content |
|---|---|---|
| benchmarks/qqbar-light-gluon-polarization14/forms.json | e9870d0cc24b3fcc795f2719bd70679c07734164fcc63c554e0e8d584e2f4072 | symbolic coefficient forms and master normalizations (14 graphs) |
| benchmarks/qqbar-incoming-nonabelian/coeffs.json | 2743ecec371a1421dbca9fb223b2e1a8a4758faccab4ad71edc7b1fd575dc9ed | exact rational coefficient functions (10 graphs) |

The 12 qqbar-bridge-partners graphs use analytic forms ported into `src/phys.rs` (one-loop bubble chains
and vertices). Neither file contains event values. No grid, stored value, comparator or error file is read
on the production path, and the former `--errors` option no longer exists.

Every output records its provenance: the raw file sha256, the normalized event sha256 and its binding, the
coefficient paths and hashes, and a source manifest. The manifest holds the sha256 of every compiled
source, embedded at build time; the binary is not hashed at run time.

## Build and test (Linux)
Requirements: Rust 2021 edition (Cargo.toml declares rust-version 1.96, the repository's top-level value; only
rustc 1.99.1 was actually used), a C toolchain and m4 for GMP/MPFR, which Symbolica builds through its
`integer-gmp` and `float-mpfr` features. This package has no direct rug, MPFR or num-complex dependency.
Symbolica comes from its git repository at the same revision as the repository's top-level Cargo.toml
(4b15efef). Symbolica is proprietary software: unrestricted use needs a licence (environment variable
`SYMBOLICA_LICENSE`).

    cd benchmarks/qqbar-light-s-channel36
    cargo build --release --locked            # add --offline with a populated cargo cache
    cargo test  --release --locked            # library + tests/physics.rs (incl. CLI tests)
    export PATH="${CARGO_TARGET_DIR:-$PWD/target}/release:$PATH"

The commands below are written for the package directory (benchmarks/qqbar-light-s-channel36) with `q36` on
PATH, and can be run in the order given. Outputs are never overwritten (O_EXCL), so each block writes new names. `scripts/reproduce.sh` works from any directory (see "Reproducing every check").

The tests use only `fixtures/` in this package plus the files cited above and
benchmarks/qqbar-bridge-partners/fixtures/{archived-point,authors1tev-point}.json. They find the repository
root as this package's directory/../..

Linux scope: CPU times come from clock_gettime (CLOCK_THREAD_CPUTIME_ID, CLOCK_PROCESS_CPUTIME_ID), peak RSS
from /proc/self/status, and outputs are created 0600 with
O_EXCL. Elsewhere the code is cfg-gated to compile, but timings read NaN and file modes are left to the
platform. Only Linux x86_64 was built and tested.

## Production command: raw event file -> written result
    q36 run --repo ../.. --prec 256 \
      --raw fixtures/E683-raw.json --name E683 --channel 'qqbar->ttH' --units GeV --roles q,qbar,t,tbar,H \
      --mt-key top_mass --mh-key higgs_mass --momenta-key momenta_GeV --mu2 mu=mt:mt2 --mu2 mu2=1GeV2:1 \
      --event-out E683.event.json --out E683.result.json

One process performs these steps:
1. Read the raw file, rejecting duplicate keys.
2. Normalize it, with every declaration explicit on the command line: channel, units, roles in the order
   q, qbar, t, tbar, H, the mass keys, the momenta key or chart, and the scales. There is no default and
   no unit conversion.
3. Validate exactly once, in exact rational arithmetic.
4. Write the normalized event (schema `qqbar-light-s-channel36/event/1`).
5. Run the exact Born computation and the grouped evaluation of all charts (scale label x {raw, exp}).
6. Write the result (schema `qqbar-light-s-channel36/result/1`).

Both files are created with O_EXCL and existing files are never overwritten. Repeating a flag, giving both
`--chart` and `--momenta-key`, or passing an unknown option is refused (exit 28).

The event binding sha256 covers the channel, units, roles, all five exact momenta including the Higgs,
both masses, the scales, the conventions, the handedness and the raw-file sha256.

Expected for E683 at mu = m_t, raw measure, group all36, eps^0:
two_re 2.18692692494021519717309189945e-6 and two_im 5.27507460830916863029053589158e-6 GeV^-2.
The event binding sha256 is 4058693cb626e79d778fbb31e05ccc157002836173d63c0f1c53e3fcfe924ed6 (it covers the raw-file sha256, so it is specific to fixtures/E683-raw.json).

### Input routes: momenta file vs exact chart
- `--momenta-key K` (the momenta route): five exact 4-momenta. JSON numbers are read as exact binary64
  rationals ("binary64-exact"). Strings are read as exact decimals ("decimal-exact") or exact p/q
  fractions ("rational-exact").
- `--chart KEY UNIT_MT` (the exact-chart route): the dimensionless invariants [s, t13, t14, t23, t24] and
  h = m_H^2/m_t^2, read from the raw file's own exact chart rather than derived from its momenta. They are
  scaled by the declared plain-decimal unit m_t.
  - The unit must equal the file's m_t exactly (`unit_rule` "exact", e.g. file "173.3" with unit 173.3).
  - Alternatively, when the file's m_t is a binary64 number, that number must be the binary64 nearest to
    the unit (`unit_rule` "binary64-nearest", e.g. file 173.3 with unit 173.3).
  - Anything else is refused as a silent mass change (GUARD[chart]).
  - h x unit^2 must reproduce the file's m_H^2 to within 1e-12 (relative).
  - The handedness is unknown on this route.
- Scale tokens: `mt2` means (m_t used)^2, i.e. the file mass on the momenta route or the unit on the chart
  route; otherwise an exact positive literal in GeV^2 is required. Scale keys found in a raw file are
  recorded but never used automatically.

### Guards (fail closed, fixed order, exit codes)
| exit | guard | exit | guard |
|---|---|---|---|
| 10 | shape | 20 | physical region (forward cone, Gram signs) |
| 11 | channel | 21 | chart |
| 12 | units | 22 | duplicate key |
| 13 | roles | 23 | unknown key |
| 14 | mass | 24 | scale |
| 15 | energy | 25 | binding |
| 16 | threshold | 26 | input / output file |
| 17 | on-shell, \|p^2-m^2\|/s <= 1e-12 | 27 | pin |
| 18 | conservation, max\|dp\|/sqrt(s) <= 1e-12 | 28 | arguments |
| 19 | Born denominators, d_k/s > 1e-12 | 29 | schema |

Exit 30 means "verification failed": `compare`, `check`, `regress` and `time` write their complete output file
first and then exit 30 if it records a failure (see "Comparison", "Internal checks" and "Timing"). Any other
nonzero exit (2) is an unexpected internal error.

## Fixtures (raw events) and how they were made
- `fixtures/E683-raw.json`: an off-grid physical event, with binary64 momenta and masses plus the original
  exact chart. Its values are copied unchanged from the original event file (sha256 96dcf0ee...); only
  diagnostic keys were dropped. That origin file is not part of this repository; the hash only records provenance,
  and nothing here reads it. No published reference values exist at this event.
- `fixtures/E683-decimal-mass-raw.json`: the same event, with the masses written as exact decimal strings
  ("173.3", "125"). It exercises exact-decimal m_t on both routes.
- `fixtures/D683x-raw.json`: a displaced event generated by this package. It is deterministic 256-bit MPFR
  output with 40 significant digits, and has no external reference. To regenerate it and compare bytes:

      q36 normalize --raw fixtures/E683-raw.json --name E683 --channel 'qqbar->ttH' --units GeV \
        --roles q,qbar,t,tbar,H --mt-key top_mass --mh-key higgs_mass --momenta-key momenta_GeV \
        --mu2 mu=mt:mt2 --mu2 mu2=1GeV2:1 --event-out E683.norm.json
      q36 displace --event E683.norm.json --name D683x --sqrt-s-ratio 11/10 --ph-ratio 4/5 \
        --h-dtheta 0 --h-dphi 0 --t-dtheta 0 --t-dphi 0 --out D683x-raw.json
      cmp D683x-raw.json fixtures/D683x-raw.json

  Recipe: work in E683's CM frame and set sqrt(s') = 11/10 sqrt(s). The Higgs keeps its direction with
  |p_H'| = 4/5 |p_H|. The t tbar system recoils, and the top direction in the t tbar rest frame is
  unchanged. The masses are unchanged.
- The anchors archived500 and authors1tev are read directly from
  benchmarks/qqbar-bridge-partners/fixtures/. `cargo test` regenerates D683x and compares it with the
  fixture byte for byte (`cli_displaced_fixture_regenerates_byte_identically`).

## Other commands
- `normalize`: raw file -> normalized event.
- `eval`: normalized event(s) -> results; `--diag` adds per-graph series and `--born-check` adds the Dirac
  matrix Born check. Both are diagnostics only.
- `displace`: generates new events.
- `mutate`: writes negative-control events.
- `check`: internal physics checks C2-C12 and mutations; exit 30 if any fails. It also fails on a coplanar event
  (handedness 0), where the parity-image and handedness controls cannot discriminate.
- `compare`: compares against the three benchmarks' published results.json; exit 30 on any failure (below).
- `regress`: compares the chart rows, exact Born overlaps and event binding of two result files; exit 30 unless
  all are equal.
- `time`: warm timing from a plan file (see Timing); exit 30 if any repeated output differs from its first.

## Comparison with the published values (`compare`)
    A=(--channel 'qqbar->ttH' --units GeV --roles q,qbar,t,tbar,H --mt-key mt_GeV --mh-key mh_GeV --momenta-key momenta_GeV)
    q36 normalize --raw ../../benchmarks/qqbar-bridge-partners/fixtures/archived-point.json --name archived "${A[@]}" \
      --mu2 mu=mt:mt2 --mu2 mu2=1GeV2:1 --event-out archived.event.json
    q36 normalize --raw ../../benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json --name authors1tev "${A[@]}" \
      --mu2 mu=mt:mt2 --mu2 mu2=30625GeV2-authors-literal:30625 --mu2 mu2=1GeV2:1 --event-out authors1tev.event.json
    q36 compare --repo ../.. --prec 256 --archived archived.event.json --authors1tev authors1tev.event.json --out compare.json

The published results.json files of the three benchmarks are read by relative path here only, never on
the production path. The comparison has 624 rows at the two anchors, archived500 and authors1tev, covering
both scales (mu = m_t and mu^2 = 1 GeV^2) and both measures:
- individual graphs;
- pooled selections, totals, groups and orientation pairs;
- colour fragments and colour-projected subsets. These use the exact C_F T_F and C_A T_F weights from
  forms.json; their sums are formed in working-precision floats, not symbolically.

Pass criterion: the block maximum relative difference over eps^-4..eps^0 must be <= 1e-12; above 1e-10 the
row fails. Own-order relative differences are also reported. A published value counts as near zero when
|published| <= 1e-13 x the block maximum; eps^+1 has no threshold.

Exit status: 0 only if every row is "pass" or "pass_exact_zero_block", no own-order difference at eps^-4..eps^0
is unexplained, and every zero classification agrees at working precision. Otherwise 30, after writing the file.

Not compared: the 8 five-flavour blocks of qqbar-incoming-nonabelian, which are outside the per-unit n_l
scope.

Known, explained outcomes. `scripts/reproduce.sh` regenerates them and asserts these exact counts (624 rows, 4
own-order investigations, 0 unexplained, 4 strict zero disagreements):
- The own-order differences at eps^-2 2Re and eps^-1 2Im exceed 1e-12 in four rows, by about 1.6e-12:
  authors1tev at mu^2 = 1 GeV^2, raw measure, bridge-partners all_12/total. These rows cancel by a factor
  of about 506, and the published file's own two equivalent totals differ in their last binary64 digits.
  The difference is binary64 summation noise in the comparator, not a defect here.
- The strict zero classification disagrees on four rows: authors1tev, polarization14
  published_CF_projection_of_six, eps^-2 2Re, one row per chart. The published value is exactly 0, while
  this package gives |value| ~ 3e-86, i.e. ~1e-79 of the block, a residue of the float summation of the
  colour-projected graphs. All four agree at working precision (2^-(prec-32) x block).

Independence: all rows share coefficient provenance with the producers of the published values. The
coefficient files are the same, and the bridge forms are ported from the same analytic expressions. The
comparison therefore establishes re-evaluation consistency, not independent verification. Pooled,
duplicate, cross-package and colour-projection rows are correlated with the primary graph rows.

Exact-zero assumptions, all checked by `check` and the tests:
- eps^-4 is zero in every grouped unit.
- D086 and D087 are scaleless four-gluon tadpoles and are exactly zero. This is stated in the
  polarization14 README and analyse.py, not in forms.json.
- The grouped reduction keeps every member graph.

Events other than archived500 and authors1tev (E683, D683x, the chart route) have no external reference.
Only internal checks apply there: trace vs Dirac matrices, 128 vs 256 bits, scale and measure laws, parity,
and additivity.

## Reproducing every check
    Q36="$(command -v q36)" scripts/reproduce.sh "${TMPDIR:-/tmp}/q36-repro"

From another directory, call the script by its path, e.g. `Q36=/path/to/q36 /path/to/repo/benchmarks/qqbar-light-s-channel36/scripts/reproduce.sh OUT`.
The script runs the seven production cases, checks the expected E683 values and binding quoted above, regresses
`normalize` + `eval` against `run`, regenerates D683x byte for byte, runs `compare` and `check` and asserts the
known outcome counts, and runs 32 negative controls with their expected exit codes. Its exit status is 0 only if
all of this holds. No results are shipped: everything is regenerated from the source, the fixtures and the cited
repository files.

## Timing (method; numbers are machine- and load-dependent, none are shipped)
- Cold: one fresh `run` process per measurement, raw file -> written result. Each measurement includes
  process start, setup (coefficient parsing, the grouped reductions and the exact series), normalization and
  validation, the event write, evaluation and the result write. Measure it externally (e.g. bash `time`, whose
  real/user/sys come from the monotonic clock and wait4 rusage at 1 ms printing resolution; user+sys is the
  scheduler runtime, its user/sys split is apportioned). Use at least 5 processes per event, interleaving events.
- Warm, from this package directory:

      mkdir D && q36 time --repo ../.. --prec 256 --plan scripts/timing-plan.json --rounds 10 --outdir D --out T.json

  The `--raw` paths inside the plan are relative to `--repo` (the repository root), so the command works from any
  directory when `--repo` and `--plan` are given accordingly. Setup runs once. Every repetition then starts from
  the raw file and writes fresh outputs, with the case order rotated each round. Every output is compared with
  round 0 of its case (exit 30 on a mismatch). Diagnostics are timed separately.

Definitions: wall = monotonic clock; thread CPU = clock_gettime(CLOCK_THREAD_CPUTIME_ID) of the single math thread;
process CPU = clock_gettime(CLOCK_PROCESS_CPUTIME_ID). Both CPU clocks are exact scheduler runtimes (reported
resolution in every timing output under `clocks`), not 10 ms or 1 ms ticks. Per-stage laps add 16 clock reads per
repetition inside the end-to-end window (well below 0.1% of it). `time` reports how many repetitions show CPU >
wall and by how much (expected: none beyond clock-read skew). Values are printed at full binary64 precision, which
is not their accuracy: on a loaded host, run-to-run variation is far larger than the clock resolution.

Wall and CPU are reported separately, as per-event medians and extrema. Build time and setup are separate.
Timings on a shared host are upper bounds for that host and load only. There is no speed guarantee
elsewhere, and timings must not be added across producers.

## One-loop libraries
This package evaluates two-loop s-channel terms only and calls no one-loop library. Where one-loop
masters are needed in this repository, prefer ninjars, then oneloopmaster, then TIRust. Those libraries
cover scalar masters up to eps^0, and only some eps^1 elementary masters. They cannot verify these
two-loop values.
