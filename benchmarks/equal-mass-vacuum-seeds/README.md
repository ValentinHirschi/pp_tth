# Equal-mass two-loop vacuum seeds at D = 19/5

Rigorous exact-rational enclosures of the one-loop tadpole and the equal-unit-mass two-loop vacuum
(sunset) integrals at one fixed point: epsilon = 1/10, D = 4 - 2 epsilon = 19/5, m^2 = 1. The
values are at exact fixed epsilon (no Laurent expansion). Analytic formulas only: no numerical
integration, no floating point, no stored or fitted values. This is a source benchmark inside the
repository (`publish = false`), not a library and not a physics result.

## Conventions

- Minkowski metric (+,-,-,-), D = 4 - 2 epsilon, h = D/2 = 19/10.
- Measure per loop d^D k / (i pi^(D/2)); propagator 1/(q^2 - m^2 + i0)^nu with m^2 = 1.
- Raw values: no exp(gamma_E epsilon), Gamma(1+epsilon) or mu factor. Principal sheet (+i0).
  All six values are real; the imaginary part is exactly 0 (vacuum integrals have no cut).
- The convention block of the output also names the massless propagator 1/(q^2 + i0)^nu; no
  massless line occurs in this package (the string is kept so the output bytes stay fixed).

| key | integral | powers (a1, a2, a3) on lines (k, l, k+l) |
|---|---|---|
| `tadpole_1` | T(1), one-loop massive tadpole | (1) on (k) |
| `vacuum_110` | T(1)^2 (sunset family with a3 = 0) | (1, 1, 0) |
| `vacuum_111` | M(1,1,1) | (1, 1, 1) |
| `vacuum_211`, `vacuum_121`, `vacuum_112` | one dotted line | (2,1,1), (1,2,1), (1,1,2) |

with M(a1,a2,a3) = int int d^Dk d^Dl / (i pi^(D/2))^2 [(k^2-m^2+i0)^a1 (l^2-m^2+i0)^a2 ((k+l)^2-m^2+i0)^a3]^-1.

## Derivation

1. Wick rotation k0 = i kE0 (no poles crossed for vacuum integrals): d^Dk/(i pi^h) -> d^DkE/pi^h,
   and each propagator 1/(k^2-m^2+i0)^nu -> (-1)^nu/(kE^2+m^2)^nu. Hence
   M(a1,a2,a3) = (-1)^(a1+a2+a3) E(a1,a2,a3) with E the Euclidean integral (measure d^DkE/pi^h).
2. Tadpole: T(a) = (-1)^a Gamma(a-h)/Gamma(a) (m^2)^(h-a). At D = 19/5, T(1) = -Gamma(-9/10) > 0.
3. Sunset, nu = (n1,n2,n3), S = n1+n2+n3, n23 = n2+n3: Feynman-parametrise the (n2,n3) bubble
   (x in (0,1), z = x(1-x) in (0,1/4]), do the radial Euler integral, giving
   2F1(n23-h, h; S-h; 1-z) with 1-z in [3/4,1). Apply the 1-z -> z connection formula (DLMF 15.8.4;
   non-degenerate because c-a-b = n1-h is not an integer) and integrate termwise in x (Beta):

       E = G1 * sum_n u_n + G2 * sum_n v_n
       G1  = Gamma(n23-h) Gamma(n1-h) / (Gamma(n1) Gamma(n2) Gamma(n3))
       u_n = (n23-h)_n (h)_n / ((1+h-n1)_n n!) * Gamma(n2+n) Gamma(n3+n) / Gamma(n23+2n)
       G2  = Gamma(S-D) Gamma(h-n1) Gamma(a2) Gamma(a3) / (Gamma(n2) Gamma(n3) Gamma(h) Gamma(a2+a3))
       v_n = (n1)_n (S-D)_n / ((1+n1-h)_n n!) * (a2)_n (a3)_n / ((a2+a3)_(2n))
       a2 = n1+n2-h, a3 = n1+n3-h

   Both series have term ratio -> 1/4.
4. Domain of validity. The termwise Beta integrals need a2 > 0 and a3 > 0. For S = 4 the Euclidean
   integral converges absolutely at D = 19/5 (S > D, every subloop power sum >= 2 > h). For (1,1,1)
   (S = 3) the representation and the dimensionally regularised integral are meromorphic in D on
   0 < Re D < 4 and agree on 0 < D < 3, hence agree at D = 19/5 by analytic continuation in D;
   Gamma(S-D) carries the UV continuation. No continuation in any kinematic variable is involved.
5. Exact relations used as controls: permutation symmetry M(2,1,1) = M(1,2,1) = M(1,1,2) (the nu1 = 2
   and nu1 = 1 branches of the formula are different), and mass homogeneity with one dot,
   M(2,1,1) = (D-3)/3 M(1,1,1) = (4/15) M(1,1,1) at m^2 = 1.

## Domains and hard guards

Every function refuses (error, nothing written) outside the domain it is proven for:
sunset powers 1..6 (power 0 must use the tadpole product), tadpole power 1..6, 0 < D < 4,
a2 > 0, a3 > 0, n1-h not an integer; Gamma only at rationals with denominator dividing 10, poles
refused; gamma_base only on (0,3]; incomplete-Gamma split base s > 1 and T = s^10 > x-1 before the
upper-tail bound is used; series length 8..2000, positive tail factors at N, tail ratio bound < 1;
precision 60..600 digits; decimal strings plain `-?[0-9]+(.[0-9]+)?` up to 4000 characters.
The binary takes no physics input: it evaluates the fixed point, and D = 1 only inside controls.

## Truncation, Gamma bounds and rounding

- Arithmetic: Symbolica/Numerica exact `Rational`/`Integer` only. Intervals [lo, hi] of rationals;
  after each step endpoints are snapped outward (true floor/ceil) to the 10^-W grid.
- Series: partial sum of the first N terms exact; for k >= N each ratio factor
  f_i(k) = (p_i+k)/(q_i+c_i k) is positive and monotone, so f_i(k) <= max(f_i(N), 1/c_i);
  with R = prod_i max(f_i(N), 1/c_i) < 1, |tail| <= |t_N| / (1-R).
- Gamma(x), 0 < x <= 3, 10x integer, T = s^10 with rational s > 1 (so T^x = s^(10x) is exact):
  Gamma(x) = T^x e^-T sum_k T^k/(x)_(k+1) + Gamma(x,T). The sum is truncated once k > 2T with a
  geometric tail of ratio T/(x+k+1) < 1/2. Upper tail: 0 <= Gamma(x,T) <= T^(x-1) e^-T for x <= 1,
  and <= T^(x-1) e^-T T/(T-x+1) for 1 < x <= 3 (integration by parts, needs T > x-1).
  e^-T is the outward reciprocal of a Taylor enclosure of e^T with geometric tail. Other arguments
  by the exact recurrence Gamma(y+1) = y Gamma(y); positive integers exactly.
- pi (controls only): Machin formula with alternating-series bounds; square and fifth roots by
  exact integer root with verified bracketing.
- Levels: L1 (W = 260, N = 220, T = (7/4)^10) and L2 (W = 360, N = 300, T = (9/5)^10). L2 is
  reported. The accuracy floor is the Gamma upper tail e^-T at the fixed T: about 10^-155 at L2
  (internal relative width >= 154 digits), about 10^-117 at L1. The series tails (about 4^-N) are
  far smaller.
- Output: lo is the largest 90-significant-digit decimal <= the internal lower bound, hi the
  smallest >= the internal upper bound (sign-correct for negative numbers too).
  `reliable_significant_digits` = largest d with hi-lo <= 10^-d min(|lo|,|hi|) (89 for all six).
  Read lo/hi as exact rationals or outward-rounded wide intervals, never as binary floating point.

## Controls and falsifiers (all in `audit.json`, 88 checks, all must be true)

- Both levels: permutation symmetry, dot/mass homogeneity, D = 1 closed forms E(1,1,1) = pi/3 and
  E(2,1,1) = E(1,2,1) = 2 pi/9, Gamma reflection / duplication / Gamma(1/2)^2 = pi / direct
  evaluation above 1, positivity of all six values, width >= 65 digits; L1 and L2 must intersect.
- Mutations that must be detected: second term sign flipped, Gamma(S-D) dropped, wrong G1 Gamma,
  wrong mass exponent, dotted value taken as the undotted one, tadpole power 2 used for power 1,
  Euclidean sign used as Minkowski, tadpole sign dropped, sunset sign flipped.
- Refusals: D = 0, 4, 21/5; powers 0 and 7; Gamma denominator 3; Gamma pole; precision and series
  caps; divergent ratio; split base s = 1 and s = 1/2; T <= x-1.
- Serialization on a positive value and on two negative values: outward direction, correct pair
  accepted, reversed pair, raised lo and lowered hi refused, sign mirror, malformed decimals refused.
- Read-back: the written file is passed through the same strict verifier as `emvs verify`.

`emvs verify FILE` refuses non-ASCII bytes, escapes, any token other than integers outside strings,
duplicate keys, missing or extra keys at any level, any changed metadata string, power or level
field, `im` other than "0", malformed or reversed bounds, bounds that do not contain the recomputed
L2 enclosure or do not meet the recomputed L1 enclosure, a wrong digit count, and any byte
difference from the regenerated document. `tools/check-negative.sh` exercises 28 such cases.

## What this package cannot establish

- Nothing about other integrals, masses, dimensions, kinematics, Laurent coefficients, amplitudes,
  differential equations, boundary matching or agreement with any other program or truncation.
- L1/L2 and the controls share the Gamma, exp and series code: their agreement is a consistency
  check, not an independent error bar. The D = 1 controls test the formula at D = 1 only.
- No accuracy below the fixed Gamma-tail floor above and no machine-checked proof.

## Requirements and licences

- Rust 1.96 or newer (tested with rustc 1.99.1, cargo 1.99.0), a C compiler, m4 and make for the
  bundled GMP/MPFR build. Dependencies are pinned in `crate/Cargo.lock`: Symbolica, Numerica and
  Graphica at git rev 394f6e16d97823ac3920e95a5537741a26622dcd, plus serde_json. Fetch once with
  network access (`cd crate && cargo fetch --locked`); builds are offline.
- Package files: same licensing posture as the rest of this repository. This directory adds no
  licence file and grants no additional rights.
- Third-party terms apply separately and are not changed by this package: Symbolica is under the
  Symbolica Source-Available License 1.0 (License.md at the pinned revision); Numerica and Graphica
  are MIT; serde_json is MIT OR Apache-2.0; GMP and MPFR (via gmp-mpfr-sys and rug) are LGPL-3.0+.
  No dependency source or binary is distributed here. Running requires your own Symbolica licence
  key under its terms; check those terms before passing on compiled binaries.
- The binary and every script exit with status 3 and no output when `SYMBOLICA_LICENSE` is unset
  or empty, or the licence check fails.

## Build, run and verify

From the repository root, outputs in a fresh directory outside the package:

    export SYMBOLICA_LICENSE=...                      # your own key
    export CARGO_TARGET_DIR=/path/outside/target      # final binaries only
    pkg=benchmarks/equal-mass-vacuum-seeds
    (cd "$pkg" && sha256sum -c MANIFEST.sha256)       # package integrity
    "$pkg"/tools/build.sh                             # cargo build --offline --locked -j3
    out=$(mktemp -d); exp="$PWD/$pkg/expected/outputs.sha256"
    "$pkg"/tools/run.sh "$out/vacuum-seeds.json" "$out/audit.json"
    (cd "$out" && sha256sum -c "$exp")
    "$pkg"/tools/verify.sh "$out/vacuum-seeds.json"
    "$pkg"/tools/check-negative.sh "$out/negative"    # new scratch directory, never deleted

Scripts never overwrite or delete files. Exit codes: 0 pass, 1 a control, read-back or verification
failed, 2 usage or existing output, 3 no licence, 5 error. Output files are created with mode 0644
(subject to umask), have sorted keys and contain no timings, hostnames or paths. Expected digests:

    vacuum-seeds.json  72bfc98cce207f816baf0fd7ef8197d22c3a7e15b0e8b092aafdb909b70e9245
    audit.json         47c494cf32bdf3e2a1e67a93742f5a9b80d7745118d944e6dfb03fc6e55e5d74

The identifier `sr16-vacuum-seeds-v1` in the vacuum file is fixed by its digest (the file is
byte-identical to the reviewed seed file it was extracted from) and carries no further meaning.
`schema/vacuum-seeds.schema.json` and `schema/audit.schema.json` describe the two files strictly
(JSON Schema 2020-12, every key required, no extra keys, metadata pinned by `const`).

## Measured cost

One reference run on a shared 384-core Linux host, nice +10, 4 pinned cores, one maths thread.
CPU = user + system seconds of the command, its children and the resource monitor.

| step | scope | CPU s | wall s | peak RSS |
|---|---|---|---|---|
| `build.sh` cold | 82 crates, dependencies already fetched, -j3 | 251 | 113 | 2.2 GiB |
| `build.sh` warm | nothing to rebuild | 0.3 | 0.3 | 1 MiB |
| `run.sh` | both levels, all controls, write, strict read-back | 5.8 | 5.4 | 8 MiB |
| `verify.sh` | recompute both levels, strict check | 5.3 | 4.8 | 8 MiB |
| `check-negative.sh` | 28 cases (each verify recomputes) | 125 | 105 | 14 MiB |

A cold build writes about 620 MiB of Cargo intermediates to the build directory and about 75 MiB
of final artifacts to `CARGO_TARGET_DIR`. Fetching is not included. Other machines will differ.

## Files

`MANIFEST.sha256` lists every other file with its SHA-256. Intended modes: 0755 for `tools/*.sh`,
0644 for everything else.
