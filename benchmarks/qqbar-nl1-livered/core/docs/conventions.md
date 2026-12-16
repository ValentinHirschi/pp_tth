# Conventions

## Process, legs and masses

q(p1) qbar(p2) -> t(p3) tbar(p4) H(p5). Incoming momenta p1 and p2, outgoing momenta p3, p4 and p5, all
with positive energy. Momentum conservation: p1 + p2 = p3 + p4 + p5.

Masses are fixed exact rationals and never come from floating point:

| quantity | value |
|----------|-------|
| mt       | 1733/10 GeV |
| mH       | 125 GeV |
| h = mH^2/mt^2 | 1562500/3003289 |

p1^2 = p2^2 = 0, p3^2 = p4^2 = mt^2, p5^2 = mH^2.

## Metric and invariants

The metric is (+,-,-,-), with contravariant components (E, px, py, pz) in GeV. The invariants are in units
of mt^2:

```text
s   = (p1 + p2)^2 / mt^2
tij = (pi - pj)^2 / mt^2      for (i,j) in (1,3), (1,4), (2,3), (2,4)
```

Together with h, these five numbers fix every scalar product. p3.p4 follows from p5^2 = mH^2.

## Event line (NL1v1)

```text
NL1v1 <s> <t13> <t14> <t23> <t24> <orientation>\n
```

- The line is exactly one line of printable ASCII, ends with a single LF, uses single spaces and has
  7 tokens.
- Each invariant is a reduced rational `NUM/DEN`: `DEN > 0`, `/1` is mandatory for integers, no `+` and no
  leading zeros, zero is written only as `0/1`, at most 200 digits per part.
- The orientation is `1` or `-1`.
- The event identity is the lowercase hex SHA-256 of the complete line, including the LF.

An event is physical when s > (2 + sqrt h)^2, the Gram determinant of (p1, p2, p3, p4) is strictly negative
(real momenta, not planar), and the exact construction below gives positive energies. Any physical rational
point is accepted. No point is looked up or matched against a list.

## Orientation

```text
orientation = sign det[p1; p2; p3; p4]
```

Here each row holds the contravariant components (E, px, py, pz) of one momentum. Equivalently, it is the
sign of eps_{mu nu rho sigma} p1^mu p2^nu p3^rho p4^sigma with eps_{0123} = +1. The sign is unchanged by
rotations and boosts (proper orthochronous Lorentz transformations). It flips under a spatial reflection
(parity) and under time reversal. Planar configurations have det = 0 and no orientation, so they are not
events.

## Realization frame (output of `realize` / `to-vectors`)

This is the centre-of-mass frame:

- p1 = q along +z and p2 = qbar along -z;
- p3 = t lies in the xz half-plane with x > 0 and y = 0;
- p4 = tbar has sign(y) = -orientation;
- p5 = H follows from conservation.

Every component is c*sqrt(r) with exact rationals c and r, and the radicand depends only on the component
index (E, x, y, z). Minkowski products are therefore exact rationals. The binary64 values reported are
proven nearest-even roundings. The exact orientation of the rounded momenta is checked as well.

`max_component_rel_err_upper` bounds |f - x| / |x| over all nonzero momentum components, where f is the
binary64 value and x the exact component. For each component the exact bin [lo, hi] of f gives
max(|f - lo|, |hi - f|) / min(|lo|, |hi|). The two sides differ when f is a power of two (either sign), so
the larger one is used. The bound includes ties, and the printed value is rounded upward to 4 significant
digits.

## Realization range

Parse acceptance and realization range are separate. The grammar accepts any physical point whose tokens
have at most 200 digits per part. Realization also needs each nonzero momentum component (GeV), the masses,
and the native and chart invariants (mt^2 units) to round to a normal binary64 with finite neighbours, roughly
2.2e-308 <= |x| < 1.8e308. Exact zeros are allowed. A physical point outside this range (for example a
component of about 1e-398 GeV built from two 200-digit tokens) is refused with an `Err` (CLI exit status 2)
before any callback runs. It does not panic. Proof intervals are kept as exact rationals and are never
re-parsed through the event grammar, so tiny components that are in range, such as about 1e-190 GeV, are
realized normally.
