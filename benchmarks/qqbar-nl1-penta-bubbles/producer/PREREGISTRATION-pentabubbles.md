# Pre-registration: q q̄ → t t̄ H n_l¹ penta-bubbles D107–D110, archived 500 GeV event

Written before any production run or comparison. The production jobs, the comparison script and the handoff follow this
file. Any departure is recorded as a numbered amendment, with the time it was made and whether results had been read.

## Route

- Kernel: the released cross-line kernel `kernel/secdec.py`, `kernel/numer.py`, copied verbatim and unchanged.
  - Dressed gluon i b′(ε)[g/(−k²)^{1+ε} + kk/(−k²)^{2+ε}], with b′ = c(D) G/(16π²).
  - The g/kk split follows the top-line family.
- Builder: `src/amp_pb.py`. Drivers: `src/run_pb.py` (longW, single grid) and `src/prod_pb.py` (metric, int, per-sector grid rule below).
- Parts:
  - **metric**: pref·b′(ε)·I_g;
  - **longW**: the Ward-reduced kk part, the sum of its non-scaleless pieces (each one triangle: C_dressed(2+ε), A_gluon, one top propagator);
  - **total** = metric + longW;
  - **int**: the same pentagon at integer power ν = 1 (plain gluon, no b′). This is the internal control, not part of the value.
- Values: colour-stripped, raw measure, μ² = 1, through ε⁰. Colour factors: D107 7/6, D108 −1/3, D109 −1/3, D110 7/6. Values are also given with colour applied.
- Event: `archived500`. C-image event `archived500C` = (p2, p1, p4, p3, pH).

## Central settings (fixed)

**metric and int** (`prod_pb.py`, defaults):
- K = 24 points on |ε| = ρ = 0.1, λ = 5, quintic map 'q'.
- Pass 1: every sector at isotropic n = 32 and 40. scale = max_ε |Σ_s I_s(40)|.
- A sector is hot if max_ε |I_s(40) − I_s(32)| > 1e-4 · scale.
- Pass 2: the 6 hot sectors with the largest difference are also computed at n = 48 and 56.
- Central value: each sector at its highest n.
- Allowance (an estimate, not a bound) per coefficient, Re and Im separately: Σ_s 3·|L_k(fac·(I_s(top) − I_s(next)))|.
  - top/next = 56/48 for refined sectors and 40/32 for the others.
  - fac = pref·b′(ε) for metric, pref for int.

**longW** (`run_pb.py`): n = 40 central, with n = 32 as the variant, at the same K, ρ, λ and map. Allowance is 3|L(40) − L(32)|.

**total**: allowance = a_metric + a_longW.

## Jobs

Heavy jobs:
- prod_pb metric and int for D107, D108, D109, D110 at archived500 (8 jobs);
- prod_pb metric for D107 and D108 at archived500C (2 jobs).

Light jobs:
- run_pb longW at n40 and n32 for D107–D110 at archived500, and for D107 and D108 at archived500C;
- run_pb longWnu1 at n40 for D108 (negative control);
- poles_pb for archived500 and archived500C;
- ctrl_pb with ninjars and tirust at archived500, all four graphs;
- builder check: run_pb D113 and D115, metric and longW, at n48 and n40, archived500.

Limits: at most 4 processes with 4 threads each, pinned to cores 204, 206, 207 and 211. CPU is measured by rusage (`/run/current-system/sw/bin/time`).

**Stop rule:** if CPU since this file exceeds 22 CPU-h, stop starting new jobs. Report what is missing.

## Tolerances

Notation: P = this route, a = its allowance. Each condition is checked per coefficient and separately for Re and Im. "max|X_k|" is the largest of |Re|, |Im| of that reference coefficient.

- **T1. ν = 1 kernel vs NinjaRS.**
  - Condition: |P_int,k − N_k| ≤ a_int,k + 1e-7·max|N_k|, for k = −2, −1, 0.
  - N_k comes from ctrl_pb: own Clifford numerator, NinjaRS tensor integrals, sign (−1)^5.
  - The pole orders ε⁻⁴ and ε⁻³ of int are covered by T3.
- **T1b. TIRust vs NinjaRS.**
  - Condition: |T_k − N_k| ≤ 1e-7·max|N_k|.
  - If TIRust cannot be run, this is reported as unmet. It does not block a graph, because NinjaRS is the required control.
- **T2. Analytic leading pole** (poles_pb: soft regions; the closed form does not share the kernel's integration).
  - metric ε⁻³: |P − A| ≤ a + 1e-9·|A|.
  - int ε⁻²: |P − A| ≤ a + 1e-9·|A|.
  - NinjaRS ε⁻² vs A: ≤ 1e-8·|A|.
- **T3. Zeros.**
  - metric ε⁻⁴ and int ε⁻⁴, ε⁻³: |·| ≤ max(a, 1e-10·max|metric ε⁻³ or int ε⁻²|).
  - longW ε⁻⁴, ε⁻³: |·| ≤ 1e-10·|A_metric ε⁻³|.
- **T4. C-conjugation, partners D108/D109 and D107/D110.**
  - Condition: |X(E^C) − Y(E)| ≤ a_X + a_Y, for metric and longW, k = −3..0.
  - Pairs: (X, Y) = (D108, D109) and (D107, D110). Partners have the same colour.
- **T5. Builder convention, released D113 and D115.**
  - Condition: |colour·P − R| ≤ 3|colour|·|P(48) − P(40)| + a_R, for metric and long, k = −3..0.
  - R and a_R are taken from `ref/crossline8/values.json`, raw_mu2=1.

## Negative controls (each must fail its check)

- **NC1, C-check without conjugation:** X(E) vs Y(E) under the T4 condition. It must fail for at least one coefficient of each pair.
- **NC2, analytic pole with the dressed soft weight 1/2 instead of 1/8:** the T2 metric ε⁻³ check must fail.
- **NC3, library sign omitted:** T1 with −N must fail.
- **NC4, ε-order shift:** T1 with P_int,k compared to N_{k+1} must fail.
- **NC5, longWnu1** (Ward pieces at power 1+ε instead of 2+ε): T3 for longW ε⁻³ must fail, or its ε⁻² must differ from longW by more than the allowance. Expectation stated before seeing it; informative if it does not hold.

## Graph status

A graph is **pass** if T1, T2, T3 and T4 (for its pair) all hold. It is **failed** if any of them fails. In that case, no value is offered for publication; it is reported.

T1b, T5 and the negative controls are reported per item.

## Disclosure: smoke and diagnostic runs before this file

All of these runs are in `runs/PB`, `runs/PBP`, `runs/poles-smoke-archived500.json`, `runs/ctrl-lib` and `logs/pb-scan`. None is reused as a production value.

- D113 metric and longW at n48 against the release (matched).
- D108 metric and longW at n32 (metric ε⁻³ 3.5e-3 off the analytic value).
- D108 metric scans at n16, n20 and n24: λ 2, 5 and 8; 'qp2'; tanh-sinh.
- D108 int at n16, 24, 32 and 40 against the ctrl smoke, which gave errors of about 60%, 11%, 1% and 1e-3.
- Per-sector D108 int at n16, 24 and 40.
- Anisotropic per-sector tests (sectors 3 and 4, with one direction at n48, and at n64).
- Driver-side automatic per-sector λ at n16 (not adopted).
- prod_pb plumbing smoke runs at toy grids for D107–D110.
- poles smoke, archived500.
- ctrl_pb smoke for D108 (NinjaRS; ε⁻² vs analytic 4e-10).

The grid rule above was chosen after seeing the D108 int diagnostics against that NinjaRS smoke value. It is calibrated on D108 int, which is therefore not blind. D107, D109 and D110, and all metric parts, are blind.
