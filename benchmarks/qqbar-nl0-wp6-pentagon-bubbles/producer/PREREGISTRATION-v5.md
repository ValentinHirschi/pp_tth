# Pre-registration v5: the 10 q q̄ n_l⁰ WP6 graphs

Written 2026-12-11T06:52Z, before any v5 computation, comparison or run. Task: coordinator v5 (06:48Z).
New files only. Not modified: the pilot record 8a4c1df8 and every file it cites (including `src/transfer_nl0.py`,
`src/compare_wp6.py`, `logs/jobs/*.sh`). v5 code is in `src/*_v5.py`; v5 runs are in `runs/v5/`; v5 logs are in `logs/v5/`.

## Part A: the 8 relation transfers (D053–D056 ghost loop, D139–D142 gluon loop)

**Inputs.**
- **Released n_l¹ hosts:** D107–D110 from `benchmarks/qqbar-nl1-penta-bubbles/fixtures/release-values.json` at commit
  c4f8872, extracted with `git show` (read-only) into `runs/v5/release-values-c4f8872.json`. The record states:
  - the sha256 of the extracted bytes;
  - the git blob id.
- **ρ:** the WP5 batch-A ρ, public at `benchmarks/qqbar-bubble-wp5-nl0/fixtures/conventions.json` (c4f8872), cited
  with its sha256. The arithmetic is the series already in `src/transfer_nl0.py` (RHO, HOST), imported unchanged.
  A1 checks that its Taylor coefficients equal the public ρ expressions.

**Rule (as WP5 batch A).** Per part P ∈ {metric, longW}, per order n = −3..0, Re and Im:
- V_X^P[n] = C_Q Σ_j ρ_P[j] V_Q^P[n−j];
- the allowance is a_X^P[n] = |C_Q| Σ_j |ρ_P[j]| a_Q^P[n−j];
- total = metric + longW, with allowances added linearly;
- values carry colour, like WP5 batch A;
- V_Q and a_Q are the released colour-stripped values and allowances, and C_Q is the released colour.

**Checks (each must pass; listed failures stay failures):**
- **A0, inputs.** The released values equal the values used in the pilot (the handoff c775ec9c's values_archived500),
  entry by entry. The allowances may differ only in the 8 F1 entries (longW ε⁻³, Re and Im, four graphs).
- **A1, ρ.** The series of transfer_nl0.RHO equal the Taylor coefficients of the public ρ expressions, exactly
  (fractions), through ε⁵. The BRST sum holds: gluon + ghost is the same for ρ_g and ρ_L.
- **A2, assumptions per pair.** Host identity between X and its partner Q (hosts.jsonl of the grouped plan), checked
  by id:
  - same fixed-label marked family;
  - same partner key;
  - same host propagators, legs and tree;
  - the dressed line is the gluon in both;
  - the same cycle up to the bubble content.
- **A3, the relation where both sides are known independently.** Public package
  `benchmarks/massless-host-bubble-insertions` (c4f8872) `results.json`. In it, every gluon-loop and ghost-loop graph is
  computed directly from its own exact closed form, with its own bubble, not through ρ. Its n_l¹ partner (same host,
  one light flavour) is given with metric and longitudinal parts.
  - For all 32 S+L graphs (16 q q̄ and 16 gg), 8 charts, parts metric and longitudinal, orders ε⁻³..ε¹ and
    2Re/2Im, the transfer T = Σ_j ρ[j] Q[n−j] (same RHO; values with colour, as there) must satisfy
    |X − T| ≤ u_X + Σ_j |ρ_j| u_Q, with u the package's abs_uncertainty.
  - Entries where both X and Q are exact zeros (the four H253 gg graphs) are counted separately, as both-zero.
  - A3 is a per-bubble test. The package's own check covered only the gluon + ghost sum.
- **Negative controls (each must fail A3 on at least one q q̄ graph):**
  - NA1: gluon and ghost ρ swapped;
  - NA2: ρ_L set to 0;
  - NA3: ρ at ε = 0 only (no ε dependence);
  - NA4: the inputs check A0 against a perturbed copy (one value × (1 + 1e-6)).

**Status.** The 8 graphs are released-ready if A0–A3 pass and NA1–NA4 fail. The values are a transfer, not an
independent evaluation; this is stated with them.

## Part B: D420 and D421, completing the pilot's controls

The rules are unchanged from PREREGISTRATION-wp6-pilot.md (sha256 91a3ce68…), with the corrected exports (fix_export.py).
- **Settings for every v5 integration:** epsrel 1e-4, maxeval 1e6, minn 1e3. These are the settings of the 4 corrected
  runs already done, so those runs are reused as the defmax-1 values.
- **New runs:**
  - C-image E^C: P420q (D107-archived500C-quark) and P421q (D108-archived500C-quark), defmax 1 and 0.5.
  - defmax 0.5 at E: P420q, P421q, and P108i (the D421 C1 allowance).
  - Package P107i (D107-archived500-int, order 0), built as before, then integrated at defmax 1 and 0.5 (C1 for D420).
- **Allowance:** a = 3σ + |V(defmax 1) − V(defmax 0.5)|, as preregistered.
- **Checks:** C1–C5 and NC1–NC5 as preregistered, computed by `src/compare_wp6.py`, unchanged, into a new output file.
- **Release values:** colour-stripped values and allowances from that comparison. The with-colour values are colour ×
  value, with the allowance |colour| × a; colour is 28/9 (D420) and −8/9 (D421).
- **T0** is reported as unmet. It is a cost goal, not a release gate.
- **Status:** a graph passes if C1–C5 hold. A failed check stays failed and is listed first.

## Budget and process

- Cap 6 CPU-h (rusage), stop rule at 6.
- Cores 204, 206, 207, 211; at most 4 processes; ≤ 4 threads each.
- A watchdog (`logs/v5/watchdog_v5.sh`) sums the finished rusage and the live session CPU. At 5.7 CPU-h it stops
  every live v5 session (process group, including compilers and integrators).
