# Part 1 pre-registration: independent check of the eight top-line light-bubble graphs

Written before any production comparison. Its sha256 is recorded in `logs/process-log.txt` at the time of writing.

## Disclosure

Before this file was written, five smoke-test runs at n = 32 (500 GeV event, raw μ² = 1) were compared with the release, only to validate the builder's normalisation:

- the direct D144 longitudinal piece agreed to ≤ 4.7e-7;
- the Ward-reduced D144, D156, D130 and D132 longitudinal pieces agreed to ≤ 4.8e-9.

These runs (`runs/K/*test32*`) are not used in any compared value.

## Compared quantity

The release is `benchmarks/qqbar-topline-eight-bubble` at commit 5623f7e (`ref/topline8-5623f7e`, hashes in `ref/topline8-5623f7e.sha256`). The comparison covers:

- the components `full_colour_long` and `full_colour_metric` for each of the 8 graphs;
- the events archived500, archived750 and authors1tev;
- the orders ε^-3 … ε^1, Re and Im separately;
- chart `raw_mu2=1` as primary;
- the three other charts by my own exact transport exp(2ε ℓ) of my raw series, with allowances transported in absolute value.

The `CF_*` and `mCA2_*` components are checked as exact colour multiples: 4/3 and −3/2 on the spanning graphs, 4/3 on the side graphs.

Mine is colour × pref × b′(ε) × I(ε), with the colour from my own explicit SU(3) contraction of the census route:

- **Metric part.** The released cross-line kernel integrates the unpinched graph directly (power 1+ε).
- **Longitudinal part.** My own integrand-level Ward reduction (`src/amp_tl.py::build_longW`), with the kernel integrating every non-scaleless piece. For D144 and D156, the unpinched graph is also integrated directly as an internal check of the reduction.

## Central value and my allowance δ_mine

- **Central:** n = 80 points per sector dimension, quintic map, λ = 8, ε circle K = 24, ρ = 0.1.
- **Variants:** n64, n96, K32 (ρ = 0.12) and λ5 (n64).
- **δ_mine**, per Re/Im, is |colour| × max(spread of {n64, n96, K32, λ5} around n80, 3 |n80 − n64|).
- **Noise floor:** δ_mine is at least 2e-12 × max(|Re|, |Im|) of that coefficient.

## Verdicts

Each verdict applies per component, with Δ = mine − released and δ_rel the released δ.

- **PASS:** |Δ| ≤ δ_mine + δ_rel.
- **UNRESOLVED:** δ_mine + δ_rel < |Δ| ≤ 10 (δ_mine + δ_rel). Listed first, with its relative size.
- **FAIL:** |Δ| > 10 (δ_mine + δ_rel).
- **ε^-3** (analytically zero): PASS if |mine ε^-3| ≤ 1e-9 × |mine ε^-2|; the released entry is compared under the same rule above.
- **Internal check, D144 and D156:** direct unpinched longitudinal vs Ward-reduced, |Δ| ≤ δ_direct + δ_W.

## Negative controls

Each must FAIL the same criterion at all three events:

1. longitudinal sign flipped;
2. Born ordering swapped (BOX_A against BOX_B, SE_A against SE_B, etc.);
3. C_F colour (4/3) used for the full colour of a spanning graph;
4. longitudinal piece with the dressed power 1+ε instead of 2+ε (own extra runs);
5. ε^1 of the release compared with my ε^0.

## Independence statement

No code of the producer ([label redacted]), reviewer ([label redacted]) or release ([label redacted]) is executed or imported:

- not `graphs.py`, `dirac.py`, `integ.py`, `longit.py`, `compute.py`, `common.py` or `assemble.py`;
- the release's `results.json` is read only as data, for the comparison.

My route uses:

- my own builder from the frozen native census routes;
- my own Ward algebra;
- my own events: 750 GeV rebuilt from the exact invariant chart, invariants agree to 3e-15;
- my own colour;
- the released cross-line kernel (`benchmarks/qqbar-crossline-dressed-boxes8/producer/src/{numer,secdec}.py`, a different package). Its code shares 12–13 identical lines with the top-line engine (generic helpers). Its Feynman-parameter table format follows the same convention (l^{2r} pairings, (−1/2)^r Γ weights), which I state as a shared convention, not shared code.
