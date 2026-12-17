# qqlive-finalize 0.5.2 API

```rust
use qqlive_finalize::{finalize_fresh, finalize_groups_fresh, finalize_untrusted_offline, check_untrusted_offline, Finalized};

// production: eight packet texts + a lower producer called once for exactly this line
let f: Finalized = finalize_fresh(line, &packets, &|l: &str| qqlive_lower::evaluate(l))?;
// production: the six in-process group producers of qqlive-core + the lower producer
let f = finalize_groups_fresh(line, &group_callbacks, &|l: &str| ctx.evaluate(l))?;
// offline record (file written earlier): labelled untrusted
let f = finalize_untrusted_offline(line, &packets, &record_text)?;
let report: String = check_untrusted_offline(line, &record_text)?;   // intake report only
let json = serde_json::to_string(&f.json)?;                          // schema qqlive-finalize-v2
```
All entries return `Err(String)` on any refusal (never a panic on malformed input); there is no partial result.
Order of work on every path: event parse and exact realization (qqlive-core), then (fresh paths) the single lower
call, strict lower intake bound to the event hash (frame, exact top-level key set, then members), packet one-line
frames, packet checks and exact sum (qqlive-core: roster, event hash, complete set, no overlap), combination.
`check_untrusted_offline` returns the intake report incl `lower_issues` (verbatim). `assemble::combine` is
crate-internal (unchecked low-level step).

## `Finalized`
Typed fields (exact rationals with linear errors, `q::R` / `q::Cx`): `bare`, `bare_l` (7 pure n_l roles), `bare_h`
(mixed8), `renormalized`, `h`, `residual`, `residual_l`, `residual_h`, `route_difference` (eps^-4..-1), `dv_bare`,
`dv_ren`, `hard`, `born_unaveraged`, `born_scale` (B a^2), `structural` (typed structural-zero checks of the mixed8
leading cells and of the lower's T_l_n_h), `closure`, `withhold`, `status`, and `json`.

## Output `qqlive-finalize-v2`
`schema`, `event_sha256`, `event_line`, `status` (`complete_diagnostic` | `untrusted_offline_diagnostic`),
`validation` (always none), `withhold_validation`, `normalisation_and_scale`, `arithmetic`, `inputs` (core report
with role records, holds, validation text, `core_trust` and on the group path `status_claims` and `groups`; lower
hash, frame, source, trust label, callback count for the fresh path, provenance check, availability, `lower_issues`;
packet list with `method`, `issues`, `held`, `notes`, status claim), `born`, `two_loop_bare_2<B|M2>`, `uv_addition`, `two_loop_uv_renormalized_2<B|M2_ren>`,
`becher_neubert_subtraction`, `H2_ren_minus_BN`, `poles` (bare, `T_total_lower`, signed residuals, closure against
the stated errors, |res|/(B a^2), per-monomial split, H pole, route difference), `laurent_double_virtual`,
`hard_finite_becher_neubert`, `structural_zero_checks`. Every number is `{value (34 digits), err (4 digits, rounded
up incl. the rendering residual), exact (rational)}`.

Changes in 0.5.0 (same schema name): keys added, except that the group path's null `inputs.core.provenance` key was
removed. `inputs.core` carries the qqlive-core role records, holds, validation text and `core_trust`,
`inputs.packets[]` carries `n_ids`, `method`, `issues`, `status_claim_note`; `withhold_validation` lists lower issue
counts, packet issues verbatim and the core status as an unauthenticated claim.

Changes in 0.5.1 (same schema name, one key added): each `structural_zero_checks[]` entry carries
`uncertainty_provenance_status` (`absent` | `caller_claim_unverified`). Library: `lower::strict_utf8_json(text, what)`
(strict lossless JSON intake of UTF-8 text, validated before ASCII conversion) and `refcheck::provenance_claim`
(blank -> absent) are public; `lower::ascii_escape` is no longer public (it is lossless only after that validation).
`refcheck::structural_zero` treated empty, whitespace, control or selected zero-width-only provenance as absent (an
incomplete list, replaced in 0.5.2); a provenance text is a caller claim, never verified.

Changes in 0.5.2 (same schema name, one key added; numbers unchanged): each `structural_zero_checks[]` entry carries
`uncertainty_provenance_input` (`omitted` | `empty` | `unsupported_no_ascii_alphanumeric` |
`ascii_alphanumeric_present`). Library: `refcheck::ProvenanceInput`, `refcheck::provenance_input` and the
`StructuralZero::provenance_input` field (a struct literal of `StructuralZero` must add it; use `structural_zero`).
`lower::strict_utf8_json` refuses a text whose objects or arrays the parser did not keep (serde_json's private number
token). The command line refuses arguments that are not valid UTF-8 (exit 2) instead of panicking.

## Provenance policy (`refcheck::provenance_claim`, `structural_zero`, mixed8 helper, command line)
A provenance argument is a caller-supplied CLAIM about the stated uncertainty: never verified, it authenticates and
validates nothing. It is accepted as a claim only on positive evidence of a source identifier: at least one ASCII
alphanumeric character `[0-9A-Za-z]` anywhere in the (valid UTF-8) text. This is a conservative rule for unverified
strings; it uses no list of invisible code points and no Unicode letter property (fillers such as U+3164 are letters
by those properties).
- Accepted: kept and reported byte for byte in `uncertainty_provenance` (formatting, bidi, filler and whitespace
  characters around or inside it retained), `uncertainty_provenance_status: caller_claim_unverified`,
  `uncertainty_provenance_input: ascii_alphanumeric_present`. A nonzero value inside a positive uncertainty is then
  `within_documented_uncertainty`.
- Not accepted: no argument (`omitted`), the empty string (`empty`) and any other text without an ASCII letter or
  digit (`unsupported_no_ascii_alphanumeric`): whitespace, controls, bidi marks, embeddings, overrides and isolates,
  format and tag characters (also outside the BMP), invisible fillers and blanks, and also visible text such as CJK or
  Greek words, symbols, fullwidth or non-ASCII digits. Reported as `uncertainty_provenance: null`, status `absent`;
  the unsupported text is not echoed. A nonzero value inside a positive uncertainty is
  `within_uncertainty_without_provenance` with `withhold_validation: true`; nothing is upgraded.
- Escape sequences are not decoded: the text `\u200e` is literal ASCII and therefore an accepted (unverified) claim.
- Labels never contradict: `uncertainty_provenance` non-null <=> status `caller_claim_unverified` <=> input
  `ascii_alphanumeric_present`; `within_documented_uncertainty` only with an accepted claim.
- Verdicts do not otherwise depend on provenance: value null -> `value_unavailable`; zero value -> `exact_zero` (a
  statement about the central value only, never evidence for an uncertainty); null uncertainty ->
  `uncertainty_unavailable`; nonzero value with zero uncertainty -> `inconsistent_nonzero_with_zero_uncertainty`
  whatever the provenance; otherwise inside or `outside_uncertainty`.

Changes to v1 (0.3.0): the T keys of `poles` renamed `T_*_lower`, the structural-zero list renamed
`structural_zero_checks` (development label removed); the legacy lower frame and its entries (`finalize`, `finalize_full`, `finalize_groups`,
`finalize_joint`, `check_lower*`) and the reference comparator were removed.

## Command line
See README.md. The command line only reads files and therefore only offers the offline (untrusted) path.

## Wiring a full producer chain
```rust
let lower = qqlive_lower::Context::new()?;                 // prepared once
for line in events {
    let f = finalize_groups_fresh(&line, &cbs, &|l: &str| lower.evaluate(l))?;   // fresh per event
}
```
`GroupCallbacks` are the six group producers of `qqlive-core` (q36+mixed8, topline8+topside6, q11, triangle6, penta4,
crossline8). A group that is not available must return an error: the finalizer then refuses the event.
