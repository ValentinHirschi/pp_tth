# Amendment A1 to PREREGISTRATION-part1.md: metric pieces only (post hoc, declared)

Written 2026-12-10 AFTER the pre-registered comparison runs/part1-compare.json had been produced and read.
This is NOT a pre-registration in the strict sense. The original pre-registered verdicts stand and are reported unchanged.

## What was seen before writing this
- Longitudinal (the task's object): all ε^-2..ε^1 components PASS. The only non-PASS entries are ε^-3 analytic-zero noise.
- Metric, central λ=8: not converged for D130 (500), D131/D132 (500, 750, 1 TeV partly), D151/D160 (all events).
  The variant spread is up to 2.6e3 × max|released| (D151, 1 TeV). The pre-registered verdicts are PASS only because δ_mine is huge.
  These metric "PASS" verdicts carry no information.
- The pre-registered lam5 variant (n64, λ=5) was compared with the release at chart raw_mu2=1, ε^-2..ε^1.
  Max deviation / max|released|: ≤ 1.7e-8 for all graphs and events, except D131, D132 at 500 GeV (1.4e-6, 1.3e-6) and D130 at 500 GeV (1.2e-7).

## Amended metric settings (metric only; longitudinal unchanged)
- Central: n80, K24, ρ0.1, λ5 (tag a5n80).
- Variants: n64 λ5 (a5n64); n96 λ5 (a5n96); K32 ρ0.12 n64 λ5 (a5K32); n80 λ3 (a3n80).
- δ_mine = |col|·max(spread over the 4 variants, 3|a5n80 − a5n64|), floor 2e-12·max(|Re|, |Im|). Same structure as the pre-registration.
- Verdicts, ε^-3 rule, charts and components: identical to PREREGISTRATION-part1.md.
- Additional informativeness criterion: the metric check is INFORMATIVE for a (graph, event) only if
  max δ_mine ≤ 1e-3 · max|released| over ε^-2..ε^1 at chart raw_mu2=1. Non-informative cells are reported as such, not as PASS.
- The 1e-6 lam5 deviations at 500 GeV seen above stay in the record whatever the amended verdict.
