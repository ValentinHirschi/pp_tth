# Group callbacks

The eight interface roles are produced by six group producers. `qqlive_core::groups::evaluate_groups` runs
the producers in process and returns the exact combined result.

```rust
pub type GroupFn = fn(&str) -> Result<String, String>;

pub struct GroupCallbacks {
    pub q36_mixed8: GroupFn,         // lines: q36, mixed8
    pub topline8_topside6: GroupFn,  // lines: topline8, topside6
    pub q11: GroupFn,                // line:  q11
    pub triangle6: GroupFn,          // line:  triangle6
    pub penta4: GroupFn,             // line:  penta4
    pub crossline8: GroupFn,         // line:  crossline8
}

qqlive_core::groups::evaluate_groups(event_line, &callbacks) -> Result<GroupSum, String>
qqlive_core::evaluate_groups(event_line, &callbacks) -> Result<String, String>   // JSON only
```

## Callback contract

Each callback receives the complete NL1v1 line, including its LF. It returns one compact `pp-tth-nl1-v1`
packet per role of its slot, one JSON object per line, in the order shown above. Every line ends with LF,
with no blank lines, no CR and no leading or trailing whitespace. `packet::render_packet` produces
conforming lines.

## Enforcement (any violation is an `Err`)

- The event must parse and realize (exactly, with certified rounding) **before** any callback runs.
- No two slots may hold the same function pointer. This is a best-effort check against wiring mistakes, not
  an identity or provenance check. Rust does not guarantee distinct addresses for distinct functions:
  identical bodies may be merged, which gives a false refusal. A trivial wrapper also gets a new address.
- Callbacks are called once each, in slot order. A callback `Err` aborts the run.
- Output: an empty output counts as a missing group. Output over 2 MiB, non-ASCII bytes, a missing final LF
  and a wrong line count (missing, extra or trailing data) are refused.
- Lines are parsed strictly: no duplicate keys, no trailing data, exactly the eight interface keys,
  decimal strings only (bare JSON numbers, NaN, Inf, hex, `+` and |exponent| > 400 are refused).
- Each line must carry the role expected at its position. The IDs and stable hashes must equal the bundled
  roster, and the packet's `event_sha256` must equal the event hash.
- No duplicate packet bytes, roles or IDs. All 8 roles and 87 IDs must be present.
- Packets whose method text contains the label SYNTHETIC (ASCII, any case) are refused. This is a
  self-declared label and not a trust boundary. It catches labelled test data, and unlabelled data cannot be
  recognized.

Callbacks are untrusted code. Their output is not authenticated: a packet's `event_sha256` only shows that
the producer hashed the line it received.

## Result

The values of all eight packets are summed as **exact rationals with their signs**. Uncertainties are
summed linearly. If any input uncertainty is `null` (unavailable), the corresponding output uncertainty is
`None`/`null`, never zero.

- `GroupSum.values[k][0|1]`: exact Re/Im for eps^(k-4). `GroupSum.errors[k][0|1]`: the matching
  uncertainty (`Option`).
- `status`: `complete_unauthenticated` when every packet claims `validated`, no uncertainty is missing and
  no issues are reported; `complete_diagnostic` otherwise. A packet's own `status` is a payload claim. It
  is reported under `status_claims` and never adopted, so this entry never returns a validated result.
  The `sum` entry and CLI report the same case as `complete_validated_by_payload_claims` (name kept for
  compatibility; its JSON carries `"validation": "none: ..."`). Neither name is a validation.
- JSON (schema `qqlive-core-groups-v1`) holds:
  - the decimal-rendered coefficients and the exact rationals;
  - per-group output and packet hashes;
  - held reasons;
  - the event realization checks.
