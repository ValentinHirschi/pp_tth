# History, recorded misses and corrections

Earlier misses are kept as failures: no threshold is re-tuned and nothing is rescored here. Reference values of
earlier comparisons are deliberately not reproduced in this package.

## Diagnostic reproduction runs of the finalizer (development record)
- Pole target. An informational target of 1e-7 x B a^2 for the bare-pole residual at eps^-1 was MISSED in every
  diagnostic reproduction run (residuals of a few times 1e-7 B a^2); the hard pole ceiling of 1e-6 B a^2 was met.
  This is recorded separately from the hard gates below.
- Hard reproduction gates. In two later diagnostic runs (called R3 and R4 in the development record) the finalizer,
  fed one externally computed role by different means, passed only 3 of 12 hard gates; 9 of 12 missed (the H2 check
  against the producer, 2 Re<H0|H2> and the hard h_nl1 term against two independent comparison sets, and both bare
  and renormalised Laurent D_k against the same two sets). In R4 the misses grew under mesh refinement and the
  signed shift was entirely the substituted role's input, propagated linearly (exact arithmetic identity). These
  gates measure reproduction of earlier calculations at a level far below the stated input uncertainties; they do
  not localise a physical error and they were not cured.
- One earlier comparison recorded a miss in a single imaginary leading cell of the n_l n_h part whose reference
  carried a zero uncertainty although the analytic value is zero; the typed structural-zero check in `refcheck.rs`
  classifies such cells (`inconsistent_nonzero_with_zero_uncertainty`) and withholds validation instead of
  snapping, flooring or dropping them.

## Wrong-core build (corrected)
- The first build and test record of 0.3.0 used an earlier, unpublished `qqlive-core` candidate as `../core`
  instead of the published core (ten core files differed). That record is not evidence for the package.
- 0.3.0 was then rebuilt and retested unchanged against the exact published `qqlive-core`; 0.4.0 is built and tested
  only against the published core (`../core`).

## 0.2.0 / 0.3.0
- 0.2.0: strict full mode for the earlier lower frame. 0.3.0: first `qqlive-lower/1` adapter (fresh bound callback
  and explicitly untrusted offline paths), written before any `qqlive-lower/1` producer output existed; its tests
  re-wrapped older records as labelled fixtures.

## 0.4.0
- `qqlive-lower/1` is the only lower frame. The earlier lower frame (with development method texts), its entries
  (`finalize`, `finalize_full`, `finalize_groups`, `finalize_joint`, `check_lower`, `check_lower_full`), the reference
  comparator and all stored reference data were removed from the package.
- Adapter corrected against ten real producer records (two five-event sequences): no dependency on the free-text
  `issues`; elementary coverage and the column key binding bound; surrounding whitespace refused; Born loop factor
  rendering bound (docs/LOWER-ADAPTER.md).
- Every finalize entry refuses unless all outputs are available; the offline path is labelled
  `untrusted_offline_diagnostic` and never reported as a callback.
- Output schema `qqlive-finalize-v2` (renamed keys, see docs/api.md).
- Shipped tests use labelled synthetic fixtures only (21 tests). Real records and the real 66-ID packets were
  used only in non-shipped integration tests: all ten real records accepted with exact values; coverage, schema,
  method, wrong-event and malformed-metadata mutants refused; the real 66-ID packet sets (three roles missing) are
  refused by the finalizer without filling anything.

## 0.5.0 (fixes after an independent review of 0.4.0; diagnostic)
An independent static review blocked 0.4.0. Recorded failures of 0.4.0 (kept): a record without the `uncertainties` member panicked
(missing-key Map indexing before the key-set check; command line exit 101 instead of 2); interior LF (pretty JSON)
was accepted although one line is documented; packet `method` and `issues` texts were dropped from the output (only
hold counts kept); the group path reported a null core `provenance` and dropped the qqlive-core role records and its
`status_claims` (unauthenticated warning); the intake report omitted the lower issues. Fixed in 0.5.0 (key set first,
checked lookups, byte frame, verbatim carriage of issues/methods/role records/trust warnings, no claim upgraded),
with regression tests; `assemble::combine` made crate-internal; offline path realizes the event before reading the
lower; timing example checks the clock call. The science misses above are unchanged by 0.5.0: R3/R4 9/12 hard gates
missed, the 1e-7 B a^2 informational pole target missed, the n_l n_h imaginary structural-zero miss kept; no
threshold re-tuned, nothing rescored, no complete real 87-ID set.

## 0.5.1 (fixes after an independent review of 0.5.0; diagnostic)
An independent static review blocked 0.5.0. Recorded failures of 0.5.0 (kept): (1) a lower record whose issue
string contained an unpaired escape introducer followed by a non-ASCII character (bytes 22 5c c3 a9 22) is not JSON,
but the frame scanner consumed the first byte of the character as the escape and the ASCII conversion then produced
an escaped backslash, so the record was accepted with the issue silently changed, on every lower path and both
offline commands; (2) a blank (empty or whitespace-only) provenance argument of the structural-zero check was
treated as documentation, so a nonzero value inside a positive uncertainty was reported
`within_documented_uncertainty` without withholding validation. Both reproduced on the unmodified 0.5.0 before any
change. Fixed in 0.5.1: the original UTF-8 text is validated before the ASCII conversion (escape set, `\u` digits,
surrogate pairs, raw controls, non-ASCII outside strings, full JSON syntax), the frame refuses any escape introducer
that does not start a JSON escape (lower and packet frames), and the conversion must be lossless; blank provenance
(empty, whitespace, control or invisible format characters only) counts as absent in the shared check used by the
library and the command line, and provenance is documented as an unverified caller claim. New regression tests
(issues::a07-a10) cover raw-byte negatives and positive controls on all lower entries and both offline commands,
non-UTF-8 files, blank and meaningful provenance, and ROLE-null uncertainty propagation versus refused LOWER nulls.
All failures above remain recorded; the science misses (R3/R4 9/12, the 1e-7 pole target, the n_l n_h imaginary
structural-zero miss) are unchanged; no complete real 87-ID set.

## 0.5.2 (fixes after an independent review of 0.5.1; diagnostic, never released as 0.5.1)
An independent static review blocked 0.5.1. Recorded failure of 0.5.1 (kept): the blank-provenance rule used an
incomplete list of invisible characters, so a provenance argument made only of a format character such as U+200E
LEFT-TO-RIGHT MARK (also U+200F, U+2066, the filler U+3164, tag characters, U+2800) was accepted as a claim and a
nonzero value inside a positive uncertainty was reported `within_documented_uncertainty` without withholding
validation, in the library, the mixed8 helper and the command line. Reproduced on the unmodified 0.5.1 before any
change, together with two further 0.5.1 failures found by the new controls: a command-line argument that is not
valid UTF-8 panicked (exit 101 instead of 2), and an object whose sole key is serde_json's private number token
(`arbitrary_precision`) was accepted in place of the integer `transport_verified_digits`. Fixed in 0.5.2: provenance
is accepted only on positive evidence of an identifier (an ASCII letter or digit anywhere, kept verbatim and
unverified); everything else is absent with an explicit `uncertainty_provenance_input` label (docs/api.md); non-UTF-8
arguments exit 2; the strict intake refuses a text whose objects or arrays were not kept by the parser. New
regression tests issues::a11-a13. No number, threshold or verdict rule other than the provenance acceptance changed.
All failures above remain recorded; the science misses (R3/R4 9/12, the 1e-7 pole target, the n_l n_h imaginary
structural-zero miss) are unchanged; no complete real 87-ID set. Test counts and coverage statements in each entry
refer to the snapshot of that version.

## Carried limitations
- No complete real input set (87 IDs) exists; no real double virtual or hard result has been formed.
- The lower's status is always diagnostic; its errors are a linear worst-case model, not a certified interval.
- Nothing in this package is a production validation.
