# qqlive-finalize

Event-generic finalizer for the light-quark-loop (n_l^1) two-loop benchmark of **q qbar -> t tbar H** under the
`pp-tth-nl1-v1` interface. For one physical NL1v1 event it combines

- the eight role packets (complex bare 2<B|M2>, eps^-4..eps^0, 87 diagram IDs, checked by `qqlive-core`), and
- one lower-order record of schema `qqlive-lower/1`, produced by the lower package
  `benchmarks/qqbar-nl1-livered/lower` (Born 2<B|B> and 2<B|D B>, one-loop projections, UV additions for n_l and
  n_l n_h, pole coefficients T, minimal Becher-Neubert subtraction, n_l^1 one-loop squares, hard cross term,
  uncertainties, provenance)

into the bare and UV-renormalised two-loop interference, the bare poles against the lower's T with signed
residuals, H = R - BN, the bare and renormalised Laurent double virtual and the finite hard result.
**It is a finalizer only**: no diagram, master, amplitude, UV constant or anomalous dimension is evaluated here and
no stored benchmark value is used. Everything is diagnostic; nothing is validated (see Limitations).

## Physical scope, masses, normalisation and units
- Process q(p1) qbar(p2) -> t(p3) tbar(p4) H(p5); coefficient of n_l^1 at n_h = 1 (multiply by n_l for n_l light
  flavours; the n_l n_h part is the `mixed8` role and the `n_l_n_h` UV piece).
- Masses mt = 1733/10 GeV = 173.3 GeV and mH = 125 GeV (exact); events are NL1v1 lines of five invariants in mt^2
  units (see `../core`).
- HV, D = 4 - 2 eps, Feynman gauge, SU(3), T_F = 1/2, decoupled top, on-shell top mass, Yukawa and fields.
- g_s = |g_Htt| = 1 and one factor a = (16 pi^2)^-1 per loop included; unaveraged colour and helicity sums;
  values in GeV^-2. exp chart: (4 pi)^eps e^{-gamma_E eps} stripped per loop, (mu^2)^eps with mu = mt.
- |M0|^2 (unaveraged) = 2<B|B>/2; the averaged Born (factor 1/36) is reported for information only.
  Diagnostic ratios use B a^2 with B = |M0|^2 unaveraged and a = 1/(16 pi^2) (256-bit MPFR, exact rational image).
- No other scale, chart, mass or scheme is accepted, and nothing is transported or rescaled.

## Formulas (per order k, Re and Im separately, exact rationals)
```text
P   = sum of the 8 packets            P_h = mixed8 (n_l n_h)     P_l = other 7 roles
R   = P + UV_l + UV_lh                (each UV piece once)
res = P - T_total  (k < 0)            res_l = P_l - T_l, res_h = P_h - T_l_n_h
H   = R - BN                          (H[k<0] - res[k] = route difference, 0 for exact lower relations)
DV_bare[k] = Re P[k] + square_bare[k]       DV_ren[k] = Re R[k] + square_ren[k]
hard = Re H[eps^0] + hard_cross       (cross exactly once)
```
Errors are linear sums of the stated errors (Re and Im separate). An unavailable packet error stays unavailable
(null with the labels of the missing inputs), never zero.

## Input paths
1. **Production, fresh bound callback** (library only):
   `finalize_fresh(line, packets, &lower_cb)` or `finalize_groups_fresh(line, &GroupCallbacks, &lower_cb)`.
   The finalizer parses and exactly realizes the event first, then calls `lower_cb` once with exactly that line and
   binds the returned record to that line's SHA-256 (`inputs.lower_source = fresh_callback`). With the lower package
   in the same program: `&|l: &str| qqlive_lower::evaluate(l)` (or a reused `qqlive_lower::Context`).
2. **Offline record, explicitly untrusted**: `finalize_untrusted_offline(line, packets, record)` and
   `check_untrusted_offline(line, record)`, and the command line (which only reads files). Status
   `untrusted_offline_diagnostic`, `inputs.lower_source = untrusted_offline_packet`. An offline record is never
   relabelled as a fresh callback.

Both paths apply the same strict `qqlive-lower/1` intake (docs/LOWER-ADAPTER.md) and require **exactly the eight
roles with all 87 IDs**; an incomplete or overlapping packet set is refused and nothing is filled in. The offline
path parses and exactly realizes the event before it reads the lower record, as the fresh paths do.

Frames: a lower record is one compact JSON line exactly as the producer writes it (at most one terminating LF; no
CR, no other LF, no space or tab outside strings), so pretty or multi-line JSON is refused; a newline inside a string
must be escaped (`\n`). Each packet text is one JSON line (at most one terminating LF; no CR, no other LF, no
surrounding whitespace), the frame `qqlive-core` uses for group outputs. Inside strings every backslash must start a
JSON escape (a literal backslash is the escaped pair). The lower record's ORIGINAL UTF-8 text is validated before
any conversion (`lower::strict_utf8_json`: escapes, `\u` digits, surrogate pairs, raw control characters, non-ASCII
outside strings, full JSON syntax); only then is it converted to ASCII escapes for the core strict parser (duplicate
keys after escape decoding, depth, number tokens, trailing data), and the conversion must be lossless. Malformed
text is refused, never repaired or reinterpreted; files that are not UTF-8 are refused by the command line. The exact
top-level key set of a record is checked before any member is read: a missing member is an error (exit 2 on the
command line), never a panic.

Carried verbatim, never upgraded: per packet `method`, `issues`, `held`, `notes` and the status claim
(`inputs.packets`); the `qqlive-core` report (`inputs.core`: role records, holds, its validation text, and on the
group path `status_claims`, `groups` and `complete_unauthenticated` if reported) with the finalizer's `core_trust`
warning; the lower's free-text `issues` (`inputs.lower_issues` and `check_untrusted_offline` -> `lower_issues`).
Packet and core status claims (`validated`, `complete_unauthenticated`, `complete_validated_by_payload_claims`) are
payload claims and appear in `withhold_validation`; the finalizer status is only ever `complete_diagnostic` or
`untrusted_offline_diagnostic`. The low-level combination step is crate-internal; use the entry points above.

## Command line
```text
qqlive-finalize finalize-untrusted-offline EVENT_FILE LOWER_FILE PACKET_FILE x8
qqlive-finalize check-untrusted-offline EVENT_FILE LOWER_FILE
qqlive-finalize structural-zero LABEL VALUE UNC [PROVENANCE]
```
Exit 0 with one JSON object on stdout, or exit 2 with the reason on stderr and nothing on stdout.
`PROVENANCE` (and the `provenance` argument of `refcheck::structural_zero`) is a caller-supplied CLAIM: it is not
verified and authenticates nothing. It is accepted only if it contains at least one ASCII letter or digit
(positive evidence of a source identifier); it is then reported verbatim (`uncertainty_provenance_status:
caller_claim_unverified`) and can yield `within_documented_uncertainty`. Any other argument (omitted, empty, or text
without an ASCII letter or digit, e.g. only whitespace, bidi or format marks, fillers such as U+3164, or CJK text)
counts as absent (`within_uncertainty_without_provenance`, validation withheld) and is labelled explicitly by
`uncertainty_provenance_input`. A nonzero value with a zero uncertainty is inconsistent whatever the provenance.
Arguments that are not valid UTF-8 are refused (exit 2). Full policy: docs/api.md.

## Build and test
The crate sits at `benchmarks/qqbar-nl1-livered/finalize` and depends on `../core` (`qqlive-core`) by path and on the
locked `numerica`, `sha2` and `serde_json` (`arbitrary_precision`). Native code: `numerica` depends on `rug`, which
builds and links GMP and MPFR (C libraries; a C toolchain is needed on first build); the library uses no other FFI
(the timing example alone calls the C library's `clock_gettime`).
```sh
cd benchmarks/qqbar-nl1-livered/finalize
cargo build --release --locked              # add --offline with a warm registry/git cache
cargo test  --release --locked -- --test-threads=1
cargo run   --release --locked --example combine_timing -- EVENT_FILE LOWER_FILE [EVENT_FILE LOWER_FILE ...]
```
The timing example reads per-thread CPU time only on 64-bit Linux (`clock_gettime`, return code checked); elsewhere
it reports wall time and `thread_cpu_s: null`.
The 34 shipped tests (tests/SELECTION.txt) use LABELLED SYNTHETIC fixtures only: synthetic `qqlive-lower/1` records
(chosen decimals in the bound frame, exactly derived T entries, marked by an issue) and hash-derived packets. The
only real inputs shipped are the event lines tests/data/{A,B,C}.nl1 (the published `qqlive-core` test events).

## Cost (one core)
Finalizer code path only, measured on one pinned core with real offline lower records and LABELLED FIXTURE role
packets (hash-derived decimals, not physics): a timing of the combination code, not a physical evaluation, and no
physical result is formed. 10 calls (two sequences of five events, first call includes one-time setup). 0.5.2: 3.2-6.6
ms wall per event end to end over four runs on a shared machine (first call 4.8-6.8 ms), thread CPU within 7 % of
wall, one thread, process peak RSS about 9 MiB; outputs identical to 0.5.1 apart from the added
`uncertainty_provenance_input` key. 0.5.1: 3.2-4.4 ms wall per event end to end in
two later runs after a first cold run of 4.5-7.4 ms (first call 3.8 ms warm-file, 7.4 ms cold; event parse and exact
realization, strict lower intake including the pre-conversion UTF-8 validation, packet frames, checks and exact sum,
combination, JSON), thread CPU within 3 % of wall, one thread, process peak RSS about 9 MiB (0.5.0: 3.1-5.2 ms;
0.4.0: 2.8-3.6 ms). The lower producer and the role producers are not included (seconds per event).

## Limitations
- Diagnostic only. `complete_diagnostic` means every output is available, not that anything is validated. Production
  validation would need independent producers and references for all inputs; none is attached here.
- A complete real input set did not exist when this version was prepared: the real role packet sets available then
  (a dated snapshot, not a statement about later coverage) covered at most 77 of the 87 IDs (q36, mixed8, topline8,
  topside6, q11, crossline8); penta4 and triangle6 (and in older sets also q11) were missing, so no real double
  virtual or hard result could be formed and the finalizer refuses such sets. `complete` anywhere in this package
  refers to central values being available, never to complete uncertainty coverage.
- Only the lower frame binds the scheme, chart, scale and masses (bound texts). Packet `method` and `issues` texts
  (where a producer may state its scheme) are carried verbatim and not interpreted; a packet's scheme claim is not
  checked by the finalizer beyond the qqlive-core contract.
- Becher-Neubert identities checked on the lower: BN[eps^-4] = 0 (Re and Im, within the stated errors) and
  BN[eps^-3] = -(4/3) a^2 2<B|B> for the real part only; the imaginary part of BN[eps^-3] is not checked.
- Lower records are producer claims: the intake checks the frame, the bound texts, the exact relations and identities
  and the provenance against bound constants; it does not re-derive numbers, the supply object or the transport
  digits (a coherent relation-preserving change of a record is accepted). The lower's errors are a linear
  worst-case model, not a certified interval, and its error strings are not bit-reproducible between runs.
- The elementary coverage (columns 0..7, 10 at orders -1..2) and the column key binding are bound to the current
  committed bank; another bank needs a reviewed release.
- Provenance arguments are unverified claims; the ASCII letter-or-digit rule is evidence of an identifier only, not of
  its truth, and visible text without an ASCII letter or digit is conservatively not accepted (docs/api.md).
- The wire-type check (an object never read as an integer) is applied to the lower record; packet texts are parsed by
  the published `qqlive-core` and were not probed for it here.
- History, earlier misses and corrections: docs/HISTORY.md. API details: docs/api.md.
