# Five-vector input

`qqlive-core from-vectors` (library: `vectors::from_vectors`) converts actual momenta into an NL1v1 line.
The line remains the primary input. This helper only produces one.

## Format (strict)

The input is ASCII with exactly six lines, each ending in LF, with single spaces and no comments or blank
lines:

```text
NL1P5v1 binary64
q    E px py pz
qbar E px py pz
t    E px py pz
tbar E px py pz
H    E px py pz
```

- **Header.** `NL1P5v1 binary64` or `NL1P5v1 exact`.
- **Legs.** The legs come in the fixed order `q qbar t tbar H`. Duplicate, missing or reordered legs are
  refused.
- **Components.** Contravariant (E, px, py, pz) in GeV, metric (+,-,-,-), in any frame. q and qbar are
  incoming, t, tbar and H outgoing, and all five energies must be > 0. Momentum conservation is
  q + qbar = t + tbar + H. Negative-energy (crossed) momenta are refused.
- **Numbers.** Decimal literals `-?(0|[1-9][0-9]*)(.[0-9]+)?([eE][+-]?[0-9]{1,3})?` with at most 40 digits
  and |exponent| <= 330. `+`, `inf`, `NaN`, hex, `1.` and `.5` are refused. Over 4096 bytes, non-ASCII,
  CR, TAB, double spaces and trailing data are refused too.
- **`binary64`.** Each literal is read as the nearest IEEE-754 binary64 value (round to nearest, ties to
  even), and the **exact rational value of that binary64 number** is used. Subnormal or underflowing values
  are refused. The report counts the literals that are not exactly representable and bounds their
  relative rationalization shift.
- **`exact`.** Each token is used literally: an exact decimal, or a reduced rational `NUM/DEN`.

The certified momenta of any NL1v1 line are available in this format:
`qqlive-core to-vectors < event.nl1`.

## What is computed

1. Input-only residuals relative to s (in GeV^2): the mass shells p^2 - m^2 against the **fixed** masses,
   and momentum conservation relative to E_q + E_qbar. A residual above the tolerance is refused.
2. **Stable invariants.** The invariants come from dot products with the fixed masses, never from the input
   masses, as exact rationals:
   `s = 2 q.qbar/mt^2`, `t13 = 1 - 2 q.t/mt^2`, `t14 = 1 - 2 q.tbar/mt^2`, `t23 = 1 - 2 qbar.t/mt^2`,
   `t24 = 1 - 2 qbar.tbar/mt^2`.
3. **Optional rounding** (`--denominator N`, 1 <= N <= 10^30). Each invariant moves to the nearest multiple
   of 1/N, ties toward +infinity. Every shift is reported in mt^2 units and relative to s.
4. **Orientation.** The sign of det[q; qbar; t; tbar] of the input. It is refused as ambiguous when
   |det|/s^2 <= 100 * tolerance (planar or nearly planar).
5. **Event.** The NL1v1 line is parsed with all physicality checks (threshold, Gram determinant, exact
   construction) and realized with certified rounding.
6. **Projection residuals.** All 15 dot products of the input, shells included, are compared with those
   of the derived event, relative to s. Any residual above the tolerance is refused. This is how
   off-shell inputs, wrong masses (for example a Higgs with mass 125.1, or a rounded h) and excessive
   rounding are caught. They are never absorbed silently.

The default tolerance is 1e-10 (`--tol X`, with 1e-30 <= X <= 1e-6). Binary64 momenta from an ordinary
generator, after boosts and rotations, typically sit at 1e-17..1e-14.

There is no lookup or snapping: the line is what the input determines. A binary64 import of a known
event's momenta gives a nearby line, not the original one. Only an explicit `--denominator` rounds, and its
shifts are reported.

## Report (schema `qqlive-core-vectors-v1`)

| field | meaning |
|-------|---------|
| `event_line`, `event_sha256`, `orientation` | the result |
| `input_sha256`, `source` | the input text hash and its mode |
| `invariants_unrounded_exact` | exact invariants before optional rounding |
| `binary64_rationalization` | count of inexact literals and the bound on their relative shift |
| `denominator_rounding` | null, or the per-invariant shifts |
| `residuals` | the largest residual and where it occurs, all 15 dot-product residuals, conservation, and the Gram-determinant shift relative to s^4 |
| `mass_shifts` | p^2 - m^2 per leg in GeV^2 and relative to s (reported, never adopted) |
| `orientation_check` | det/s^2 and the ambiguity threshold |
| `realization` | certified orientation and the component rounding bound of the derived event |

Errors go to stderr with exit status 2. Each message names the failing check (for example
`residual too large: mass shell of t ...`, `orientation ambiguous ...`, `leg q has non-positive energy`).
