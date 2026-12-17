# qqbar-elementary

Elementary one-loop scalar cells of the ordered q qbar -> t tbar H scalar bank, through
epsilon^+2, at exact NL1v1 events. Columns 0..=10 of the bank key list:

| index | key | q (units mt^2) |
|---|---|---|
| 0 | tadpole(mt) | - |
| 1 | bubble(0,0) | s |
| 2, 3 | bubble(0,mt) | s+t14+t24-1, s+t13+t23-1 |
| 4, 5, 6, 7 | bubble(0,mt) | t24, t23, t14, t13 |
| 8, 9 | bubble(mt,mt) | s, h |
| 10 | bubble(mt,mt) | 4+h-s-t13-t14-t23-t24 |

Normalisation (raw): measure d^Dk/(i pi^(D/2)), D = 4 - 2 eps, propagators (k+r)^2 - m^2 + i0,
mt^2 = mu^2 = 1, no Gamma-function or exp(gamma_E eps) prefactor:

    tadpole = Gamma(1+eps) / (eps (1-eps))
    bubble  = Gamma(1+eps) / eps * int_0^1 (F(x) - i0)^(-eps) dx,  F = m0 x + m1 (1-x) - q x (1-x)

Orders -2..+2 are reported for every requested column. Order -2 is a structural zero (single-pole
cells) and is printed as "0" with error "0". Key hashes are SHA-256 of the canonical compact
sorted JSON key, identical to the public bank key file.

## Method

* Primary: the cubic log moments int log^k(F - i0), k = 0..3, by tanh-sinh quadrature with F
  factorised at its exact real roots, [0,1] split at interior roots and endpoint logarithms taken
  from stored log t and log(1-t). Resolution ladder 8, 16, ..., 512 nodes per unit until two
  successive levels agree to 2^-(p1-48) relative; precision ladder p1 = 256 and p2 = 352 bits.
  The tadpole is the exact Gamma expansion.
* Independent per-column check through +2: exact Gamma form (tadpole is cross-checked by quadrature
  of int (1-x)^(-eps)), the exact massless form, and Gauss hypergeometric representations of the
  mixed and equal-mass integrals summed as convergent series (direct, Pfaff, 1/z and 1-z
  continuations, chosen by the smallest convergence ratio, refused above 0.9).
* Ordinary closed forms at orders -1, 0 and exact identities: Re eps^-1 = 1, Im eps^-1 = 0,
  Im eps^0 = pi |{x : F(x) < 0}| on the +i0 sheet.
* Errors are absolute and componentwise: resolution difference + precision difference + rounding
  floor 2^-(p1-32) |v| + the actual rounding of the printed 60-significant-digit decimal (re-parsed
  and differenced at the working precision); error strings have 3 significant digits and are
  rounded strictly upward.
* A column is `validated` only if every check passes; `evaluate` returns an error otherwise.

## Use

    # workspace member of ../ (qqlive-lower): build and test from there
    cargo build --release --locked -p qqbar-elementary
    target/release/qqbar-elementary < elementary/tests/events/A.nl1
    target/release/qqbar-elementary --batch < events.nl1        # one per line, timing on stderr
    target/release/qqbar-elementary --chart H S T13 T14 T23 T24  # exact coordinate chart

Options: `--keys 0,1,...` (subset of 0..=10), `--max-order N` (-2..2; anything deeper is refused).

Library:

```rust
let json: String = qqbar_elementary::evaluate(line)?;          // all 11 columns, orders -2..+2
let ctx = qqbar_elementary::Context::new();                     // reusable prepared nodes/constants
let ev = ctx.evaluate_line(line, &[0, 1, 2], 2)?;               // typed: ev.cell(key, order)
```

Output: canonical compact ASCII JSON with sorted object keys: `event_sha256`, `invariants`,
`keys`, `key_sha256`, `ordered_key_map_sha256` (SHA-256 of the compact JSON object index -> key
hash), `cells` as `[index, order, Re, Im, errRe, errIm]` with decimal strings, per-key routes and
checks, `status` and `issues`.

The graft formatter (library only; used in process by qqlive-lower) builds, per event, `schema`, `event_sha256`, `ordered_keys_sha256` (hash of
the full 33-column bank key list), `chart_exact` ([h, s, t13, t14, t23, t24] reduced NUM/DEN),
`source` and exactly 36 rows: columns 0..7 and 10, orders -1, 0, +1, +2.

## Input

One ASCII line `NL1v1 s t13 t14 t23 t24 orientation` with LF; reduced NUM/DEN tokens (DEN > 0,
including /1); orientation 1 or -1; mt = 1733/10 GeV, mH = 125 GeV, h = 1562500/3003289. Events
below the production threshold or with a non-negative Gram determinant of (p1..p4) are refused.
The scalar cells do not depend on the orientation.

## Dependencies

numerica (git rev 4b15efe, arbitrary precision Float; transitively rug and gmp-mpfr-sys, i.e.
GMP/MPFR; features integer-gmp and float-mpfr only), sha2, serde_json (float_roundtrip, the
workspace-unified feature; decimal values are strings, so `arbitrary_precision` is not needed). The lock
file is the workspace lock of ../Cargo.lock. Single-threaded; no network, no files read at run time.
