# Analytic enclosures of four two-loop one-mass masters

Rigorous interval enclosures of the Laurent coefficients, orders e^-4 .. e^3, of four two-loop
master integrals with one unit mass, evaluated at one exact Euclidean point. Analytic formulas only:
no numerical integration, no fitted or stored values. This is a source benchmark inside the
repository (`publish = false`), not a library and not a physics result.

## Conventions

- Minkowski metric (+,-,-,-), D = 4 - 2e, d = D/2 = 2 - e.
- Measure per loop: d^D l / (i pi^(D/2)). Massive propagator 1/(q^2 - m^2 + i0)^nu, massless
  propagator 1/(q^2 + i0)^nu. Unit mass m = 1 and mu = m, so every quantity is dimensionless.
- `raw` is the integral in this measure on the principal sheet (+i0).
  `normalized` = exp(2 gamma_E e) * raw (one factor E = exp(gamma_E e) per loop).
- The formulas below give the normalized masters; raw is the same with E -> 1.

| label | integral | normalized closed form |
|---|---|---|
| `tadpole_sq` | product of two massive tadpoles | T^2 |
| `tadpole_x_bubble` | massive tadpole times one-mass bubble (one massless, one massive line) | T * E Gamma(e)/(1-e) * 2F1(e, 1; 2-e; s) |
| `sunrise_111` | sunrise, two massless lines and one massive line, unit powers | S(1,1,1) |
| `sunrise_211` | as above, first massless line squared (one dot) | S(2,1,1) |

with T = E Gamma(1+e) / (e (1-e)), h = a + b - d and

    S(a,b,c) = (-1)^(a+b+c) E^2 Gamma(h) Gamma(d-a) Gamma(d-b) Gamma(h+c-d)
               / [Gamma(a) Gamma(b) Gamma(c) Gamma(d)] * 2F1(h+c-d, h; d; s)

(a, b massless powers, c massive power). s = p^2/m^2 is the external invariant.
All four masters start at e^-2; orders e^-4 and e^-3 are reported as exact structural zeros.

## Domain and fixed point

Accepted inputs: exact rationals with **s < 0** and **u > 2**. Anything else is refused before any
arithmetic (exit 5, message `kinematics outside validated domain (need s<0, u>2)`, no file written).

- s < 0 (Euclidean): the 2F1 series run at z = s/(s-1) in (0, 1); all coefficients are real and the
  imaginary parts are exact zeros.
- u is used only by a signed above-threshold control of the bubble. That control evaluates 2F1 at
  w = -1/(u-1), and the series needs |w| < 1, that is u > 2. With u + i0 the e^-1 coefficient of
  `tadpole_x_bubble` has Im = +pi (u-1)/u, with u - i0 it is -pi (u-1)/u. The control also checks
  that the direct series is refused at |z| >= 1.

The bundled fixture `fixtures/kinematics.json` is the only supported point:
s = -6149756259985921/2^51 (about -2.731) and u = 3682216965512563/2^50 (about 3.270).

## Method, convergence and error limits

- Arithmetic: Symbolica/Numerica `RealBall` intervals with directed MPFR rounding at 256 and
  384 bits, starting from exact rationals. p384 values are the reported enclosures; p256 is an
  independent-precision control and every pair must intersect.
- Gamma functions: Laurent jets from the exact log-Gamma Taylor series with bounded zeta values.
- 2F1: two Pfaff routes (R1, R2), plus a connection-formula route (R3) for the bubble. Series tails
  use a geometric majorant on |e| = 1 with Cauchy coefficient bounds; a route is refused if
  |z| >= 1 or the tail ratio bound is >= 1.
- Constants: pi (Machin), ln 2 (atanh), zeta3 (Apery) with explicit tails; gamma_E (N = 256) and
  zeta5 (N = 128) by Euler-Maclaurin with the first omitted term as remainder bound.
- Output: lo/hi are outward 48-digit decimals (true floor/ceil, sign-correct); center is the nearest
  50-digit decimal of the midpoint and radius_out is rounded up so that center +- radius_out
  contains the internal interval. After writing, the file is read back and every emitted value is
  re-checked by exact rational comparison.

Shared error limits:

- The fixed Euler-Maclaurin cutoffs cap the accuracy at about 3.03e-44 absolute and 8.08e-45
  relative half-width at p384, independent of the bit precision. Both precisions share them.
- All routes share the constants, the Gamma jets and the jet arithmetic, and R1/R2 share the Gamma
  prefactor. Route and precision agreement are consistency checks, not extra error bars.
- The Euler-Maclaurin remainder relies on the standard theorem for completely monotone summands;
  MPFR comparisons of constants are estimates and never enter an enclosure.
- f64 is used only for starting guesses (logarithm scaling, decimal exponent), each re-checked exactly.

Independent checks in the output: exact valuation -2, leading rationals (1, 1, 1/2, -1/2), e^-1
closed forms (2, 3 + X, 3/2 - s/4, -3/2 - X with X = (1-s) ln(1-s)/s), `tadpole_sq` e^0 = 3 + zeta2,
the s = 0 limit, dot symmetry S(1,2,1) = S(2,1,1), the moved dot S(1,1,2), the signed cut control,
cross-precision intersection and serialization falsifiers.

## What these masters cannot establish

- Nothing about amplitudes, cross sections or other integrals, kinematic points or masses.
- Orders e^0 .. e^3 of `tadpole_x_bubble`, `sunrise_111` and `sunrise_211` have no independent
  closed form here; they rest on route agreement and precision escalation with shared components.
- No accuracy below the Euler-Maclaurin floor above, no machine-checked proof, and no comparison
  with any stored numerical result.

## Requirements and licences

- Rust 1.96 or newer (Symbolica at the pinned revision requires it; tested with 1.99), a C compiler,
  m4 and make for the bundled GMP/MPFR build. Dependencies are pinned in `crate/Cargo.lock`:
  Symbolica, Numerica and Graphica at git rev 394f6e16d97823ac3920e95a5537741a26622dcd, plus
  serde_json. Fetch once with network access (`cd crate && cargo fetch --locked`); builds are offline.
- Package files: same licensing posture as the rest of this repository. This directory adds no
  licence file and grants no additional rights.
- Third-party terms apply separately and are not changed by this package: Symbolica is under the
  Symbolica Source-Available License 1.0 (License.md at the pinned revision); Numerica and Graphica
  are MIT; serde_json is MIT OR Apache-2.0; GMP and MPFR (via gmp-mpfr-sys and rug) are LGPL-3.0+.
  No dependency source or binary is distributed here. Running requires your own Symbolica licence
  key under its terms; check those terms before passing on compiled binaries.
- The scripts and the binary exit with status 3 and no output when `SYMBOLICA_LICENSE` is not set
  or the licence check fails.

## Build, run and verify

From the repository root, with outputs in a fresh directory outside the package:

    export SYMBOLICA_LICENSE=...                      # your own key
    export CARGO_TARGET_DIR=/path/outside/target      # final binaries
    pkg=benchmarks/analytic-four-masters
    (cd "$pkg" && sha256sum -c MANIFEST.sha256)       # package integrity
    "$pkg"/tools/build.sh                             # cargo build --offline --locked -j3
    out=$(mktemp -d); exp="$PWD/$pkg/expected/outputs.sha256"
    "$pkg"/tools/run.sh "$out/endpoints.json" "$out/audit.json"
    (cd "$out" && sha256sum -c "$exp")
    "$pkg"/tools/check-domain.sh                      # refusal tests, scratch under TMPDIR

`run.sh` prints `pass=true endpoints_sha256=...` and never overwrites existing files; an optional
third argument selects another fixture. Exit codes: 0 pass, 1 a control or read-back check failed,
2 usage or existing output, 3 no licence, 5 error or input outside the domain.

The output has sorted keys and no timings, hostnames or paths. On the bundled fixture:

    endpoints.json  5c6d483773267488088495e722718fda752a3ca6008228dae7cc11a881a0bb8d
    audit.json      c0e6e944a951272b07087891260bffad5b8bb48a26171ded735a616624d4188d

Identifiers (`sr15-analytic-four-v2` in the output, fixture schema `sr15-kinematics-fixture-v1`, binary
`sr15a`, crate `hkc`) are fixed by these digests and the lock file and carry no further meaning.

## Measured cost

One reference run on a shared 384-core Linux host, nice +10, 4 pinned cores, one maths thread,
rustc 1.99.1. CPU = user + system seconds of the command and its children; wall = elapsed seconds.

| step | scope | CPU s | wall s | peak RSS |
|---|---|---|---|---|
| `build.sh` | cold build of 82 crates, dependencies already fetched, -j3 | 185.0 | 99.9 | 2.1 GiB |
| `run.sh` | both precisions, all controls, write and read-back audit | 14.5 | 15.1 | 9 MiB |
| `check-domain.sh` | five refusal cases | 0.1 | 0.2 | 9 MiB |

Fetching dependencies is not included. Times on other machines will differ.

## Files

`MANIFEST.sha256` lists every other file with its SHA-256.
