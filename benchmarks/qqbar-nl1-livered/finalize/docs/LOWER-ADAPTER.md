# `qqlive-lower/1` intake (0.5.2)

Records of the lower package `benchmarks/qqbar-nl1-livered/lower` (`qqlive-lower 0.1.0`) are the only lower input.
One compact JSON object on one line, optionally one terminating LF; at most 1 MiB; no CR, no other LF (pretty or
multi-line JSON refused; newlines inside strings escaped as `\n`), no space or tab outside strings, no duplicate keys,
no trailing data, no JSON null anywhere, every backslash inside a string starts a JSON escape, and the original UTF-8 text
is validated before its ASCII conversion (lossless). The frame is checked on the bytes before parsing (the qqlive-core strict
parser alone would accept LF as JSON whitespace). The exact top-level key set is checked before any member is read,
so a record missing any member (for example `uncertainties`) is refused with an error, never a panic.

Checked (refusal on any mismatch):
- exact key sets of every object (16 top-level keys including `provenance`);
- `schema` = `qqlive-lower/1`, `role` = `lower`, `status` = `diagnostic` (a self-declared validation is refused);
- byte-exact producer texts (src/frozen.rs): method, conventions (chart exp with mu = mt, HV scheme, units,
  flavour, pairs, process, projection, no-null tuples), masses mt = 1733/10 and mH = 125, definitions of T, BN,
  squares and cross, Born derivative, UV scheme, uncertainty model, Born loop factor rendering; the UV loop factor
  is a JSON number equal to it, and it equals 1/(16 pi^2) within 1e-15;
- the event hash equals the SHA-256 of the exact NL1v1 line given to the finalizer;
- decimal strings only for values and errors, errors unsigned, Re 2<B|B> > 0 with Im within its error;
- relations within 2^-50 relative: T_total = T_l + T_l_n_h, T_l = BN - UV_l, T_l_n_h = -UV_lh (each order, Re
  and Im); public Becher-Neubert identities BN[-4] = 0 and BN[-3] = -(4/3) a^2 2<B|B>;
- provenance: package, the four committed data-file hashes, projection master order hash = bank ordered key list
  hash, elementary package and schema, column key binding hash, elementary coverage (columns 0..7, 10; orders -1..2),
  supply object hash well formed, heavy route in a closed list of two, transport digits equal in provenance and
  uncertainties.

Not parsed: `issues` (free text; the producer documents its wording as changeable; required distinct and
non-blank); reported verbatim in the finalized JSON (`inputs.lower_issues`) and in the intake report
(`lower_issues`), never upgraded. BN[-3] identity: real part only. Not re-derived: numbers, the supply object, the transport digits claim. A coherent change that keeps
every relation is accepted by intake; only an independent lower or reference comparison can detect it.

## Adapter corrections against real producer output (0.3.0 -> 0.4.0)
0.3.0 had been written before any `qqlive-lower/1` output existed (its tests re-wrapped older records). Checked
against ten real records of two five-event producer sequences:
- 0.3.0 required the heavy route and the supply object hash to appear in the `issues` text; the producer documents
  `issues` as free text, so this dependency was removed.
- 0.3.0 accepted any increasing elementary column list and did not check the column key binding hash; both are now
  bound (a +/-2 change of the coverage is refused).
- 0.3.0 accepted surrounding whitespace beyond the single LF (the record hash then differs from the producer's
  bytes); refused now.
- The Born loop factor rendering is bound, and a record must carry `provenance` (no legacy frame).
All ten real records are accepted unchanged by 0.4.0, with every value and error reproduced exactly.

## 0.4.0 -> 0.5.0 (independent review of 0.4.0)
- 0.4.0 indexed `uncertainties` before the top-level key check: a record without it panicked (command line exit
  101) instead of being refused. The key set is now checked first and every lookup is checked.
- 0.4.0 only stripped one LF and checked the margins; an interior LF (pretty JSON) was accepted because the strict
  parser treats it as whitespace. Refused now (also spaces or tabs outside strings).
- The intake report now carries the lower's `issues` verbatim. All ten real records are still accepted unchanged.

## 0.5.0 -> 0.5.1 (independent review of 0.5.0)
- 0.5.0 accepted an issue string with an unpaired escape introducer before a non-ASCII character (not JSON): the
  frame scanner took the first byte of the character as the escape and the ASCII conversion for the core parser
  turned it into an escaped backslash, silently changing the issue. Now the frame refuses any escape introducer that
  does not start a JSON escape, and the original UTF-8 text is validated (escapes, `\u` digits, surrogate pairs, raw
  control characters, non-ASCII outside strings, full JSON syntax) before the ASCII conversion, which must be
  lossless. Paired backslashes before non-ASCII text, Unicode escapes and escaped newlines are accepted and decoded
  exactly. All ten real records are still accepted unchanged.

## 0.5.1 -> 0.5.2 (independent review of 0.5.1)
- 0.5.1 accepted an object whose sole key is serde_json's private number token (`arbitrary_precision`) with the
  string value "10" in place of the integer `transport_verified_digits` (provenance or uncertainties): the parser
  turned the object into the number 10. Now the number of objects and arrays in the parsed value must equal the
  number opened in the text, so such a record is refused before its value is used (also with a `\u0024`-escaped key).
  All ten real records are still accepted unchanged.
