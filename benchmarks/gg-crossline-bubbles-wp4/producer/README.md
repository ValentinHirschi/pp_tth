# gg cross-line kernel: WP4 production (closing graphs)

This directory computes all WP4 cross-line graphs:
- 16 fixed families (15 new, plus the pilot family H4669eae71a);
- 24 light-quark hosts, each with its ghost-loop and gluon-loop partner from the bubble relation;
- 72 graphs in total (69 new, plus the 3 pilot graphs).

Each graph is computed for both events (`archived`, √s = 500 GeV; `authors1tev`, √s = 1 TeV), in all four charts, at orders ε^-4..ε^0, for the parts graph, metric and longitudinal.

The binary is `gg_crossline` at commit a266842 (sha256 in `runs/binary.sha256`). It uses the second-order subtraction and the non-Abelian (Ward) reduction exactly as validated in `../gg-crossline-kernel-pilot`, with the same conventions; see that README. Every value is produced in Rust. The Python files only plan the runs, run them, or compare JSON files.

## Files

| file | content |
|---|---|
| `plan_wp4.py` → `runs/plan-wp4.json` | hosts, partners (host-identity check), weights, cross families, route condition |
| `make_events.py` → `events/*.json` | permuted events b (p1↔p2), t (p3↔p4, C-conjugation), bt |
| `make_jobs.py` → `runs/jobs.txt`, `runs/jobs-lam-extra.txt` | every command (97 + 4) |
| `run_jobs.sh`, `run_rusage.py` | pinned runner (taskset, ≤ 4 threads); CPU from getrusage(RUSAGE_CHILDREN) into `runs/cpu-ledger.jsonl` |
| `runs/<host>-{nominal,highres,permuted,lam4,lastset,lam4-highres,lam12}.json` | run outputs |
| `runs/lib-request.json`, `lib-output.json`, `lib-combine.json` | one-loop library cross-check (NinjaRS) |
| `onelooplib/` | the separate library driver (NinjaRS + its pinned Symbolica); see below |
| `analyse.py` → `runs/summary-final.json` | per host, per graph and per control; `runs/summary.json` is the first pass, before the λ=12 and high-resolution λ=4 runs |
| `lam_compare.py` → `runs/lam-compare.txt` | λ variation for D0470 and D0478 |

## Methods per cross family

The nominal settings are K = 32, ρ = 0.12, npts = hnpts = 128. The high-resolution settings are K = 48, ρ = 0.15, npts = hnpts = 192. The high-resolution A-reduced value is the primary value.

| cross family | hosts | metric part | longitudinal part |
|---|---|---|---|
| X4669eae71a | 4 | route A and route B | A-direct (second-order subtraction), A-reduced, B-reduced |
| X943a7fd494 | 8 | route A and route B | A-reduced and B-reduced (A-direct would need a third-order subtraction) |
| Xa4b01b253d | 8 | **route A only** (single-route) | A-direct, A-reduced, AB-reduced (reduced pieces on route B) |
| X1ac46373a4 | 4 | **route A only** (single-route) | **route A only**: A-direct and A-reduced |

The single-route parts are the metric parts of 36 graphs (12 hosts × 3 bubbles) and the longitudinal parts of 12 graphs (X1ac46373a4). They carry these extra controls:

1. **Integer-power control.** At ν_d = 1, the metric part is an ordinary one-loop tensor integral.
   - `gg_crossline lib-request` turns it into a polynomial in k̂ and (k̃²)^j.
   - NinjaRS (oneloopmaster's library, with its own pinned Symbolica) evaluates it as a separate binary that exchanges data through files.
   - `lib-combine` compares the result with route A, and with route B where it applies.
2. **Analytic leading pole.** The ε^-1 coefficient of the dressed metric host (ν_d = 1+ε) is ½ of the integer-power ε^-1 coefficient. Reason: the collinear endpoint goes as λ^(−1−2ε) instead of λ^(−1−ε).
   - The relation holds wherever the integer-power metric part has only a single pole.
   - In the double-pole families, the leading coefficients (ε^-2) are compared instead. The ratio is ¼ on the two-route family X943a7fd494, which follows from two endpoint variables with exponent −1−2ε instead of −1−ε. It is ⅓ on Xa4b01b253d, a ratio that is observed, not derived.
3. **C-conjugation and beam-swap partners.** Each host is evaluated at the permuted events σE (σ = b, t, bt) and matched to a host G' of the same cross family with G(σE) = ±G'(E), optionally complex-conjugated. The match is over all bubbles, charts, parts and orders.
4. **Contour and sector variations.**
   - λ = 4 and λ = 12 (nominal λ = 8);
   - λ = 4 at high resolution, for D0470 and D0478;
   - the last minimal hitting set in the sector decomposition (`--last-set 1`).

## Results

The table gives, per fixed family, the uncertainty. It is the maximum over:
- both events, the A-reduced charts and parts, and orders, relative to the maximum coefficient per (chart, part);
- nominal versus high resolution;
- route and method differences;
- the λ and last-set variations.

| fixed family | cross family | hosts | graphs | metric part | uncertainty |
|---|---|---|---|---|---|
| H4669eae71a (pilot) | X4669eae71a | D0500 | 3 | two routes | 4.8e-10 |
| H61bc458c65 | X4669eae71a | D0504 | 3 | two routes | 4.4e-10 |
| Hb38c4945c5 | X4669eae71a | D0472 | 3 | two routes | 3.9e-07 |
| Hb67775ff98 | X4669eae71a | D0476 | 3 | two routes | 3.6e-10 |
| H698eb77af1 | X943a7fd494 | D0486, D0489 | 6 | two routes | 2.3e-09 |
| H75b0b74ea4 | X943a7fd494 | D0495, D0501 | 6 | two routes | 2.6e-09 |
| H943a7fd494 | X943a7fd494 | D0467, D0473 | 6 | two routes | 2.6e-09 |
| Hf3ce690a23 | X943a7fd494 | D0458, D0461 | 6 | two routes | 6.1e-09 |
| H31a37896a7 | Xa4b01b253d | D0491, D0493 | 6 | single-route | 2.3e-09 |
| H5fe52ddc85 | Xa4b01b253d | D0497, D0503 | 6 | single-route | 3.6e-09 |
| H933ef10616 | Xa4b01b253d | D0469, D0475 | 6 | single-route | 2.6e-09 |
| Ha4b01b253d | Xa4b01b253d | D0463, D0465 | 6 | single-route | 1.1e-08 |
| H1ac46373a4 | X1ac46373a4 | D0498 | 3 | single-route | 8.7e-10 |
| H3d875ce419 | X1ac46373a4 | D0506 | 3 | single-route | 1.1e-09 |
| H823ff6b597 | X1ac46373a4 | D0470 | 3 | single-route | **1.3e-03** (1 TeV, mu=mt charts, longitudinal; see below) |
| Hf53d98ec0b | X1ac46373a4 | D0478 | 3 | single-route | 1.6e-08 |

Controls, as maxima over all 24 hosts × 2 events unless stated:

- Route A against route B, two-route parts:
  - metric part: ≤ 7.6e-10;
  - reduced longitudinal part: ≤ 8.2e-11;
  - reduced against direct longitudinal (route A): ≤ 2.0e-9 (D0470 at 1 TeV; ≤ 4.4e-10 elsewhere).
- Integer-power control, route A against NinjaRS: ≤ 1.3e-11 on all 48 host-events. Route B against NinjaRS, where it applies: ≤ 5e-14.
- Leading pole:
  - ½ relation at ε^-1: ≤ 1.1e-11 on the 16 single-pole host-events (X4669eae71a, X1ac46373a4);
  - ¼ at ε^-2: ≤ 9e-14 on X943a7fd494;
  - ⅓ at ε^-2: ≤ 8e-14 on Xa4b01b253d.
- Permuted partners: every permuted host matches a host of its own cross family, with sign +1 and no conjugation, at ≤ 2.0e-12. Note on the next-best match:
  - in X4669eae71a and X1ac46373a4 the next-best candidate is ≥ 0.38 away;
  - in X943a7fd494 and Xa4b01b253d the hosts come in value-identical pairs, so the next-best candidate is the twin at 4e-11 to 6e-10. The pairing is therefore ambiguous within a twin pair, but the match itself is not.
- Pilot reproduction (D0500 nominal against `../gg-crossline-kernel-pilot/runs/pilot-nominal.json`): 0.0, bit-identical.

## Failed or limited controls

1. **λ = 4 at 1 TeV on D0470 and D0478 (X1ac46373a4, single-route longitudinal).** The nominal λ = 4 runs differ from λ = 8:
   - D0470: 1.2 for A-direct and 0.29 for A-reduced, in the mu=mt charts;
   - D0478: 6.6e-4.

   The host series differ only at 2e-6 (D0470). The mu=mt charts of the longitudinal part cancel by about two orders of magnitude, which turns this into a large relative difference.

   λ = 4 converges towards λ = 8 as the resolution increases. At high resolution the A-reduced difference falls to 1.3e-3 (D0470) and 1.6e-8 (D0478). λ = 12 agrees with λ = 8 at 4.0e-6 (D0470) and 4.5e-10 (D0478). The metric part agrees at ≤ 1.1e-8 for every λ.

   The uncertainty quoted for D0470 includes the λ = 4 high-resolution spread of 1.3e-3. It is the only graph family above 4e-7.
2. **Last minimal hitting set has no effect.** Every WP4 host is a 2–3 propagator piece with a unique minimal hitting set. `--last-set 1` therefore reproduces the default decomposition bit for bit, so it is not an independent control here.
3. **Analytic leading pole.** The ½ relation at ε^-1 does not apply to X943a7fd494 or Xa4b01b253d, where the integer-power metric part has an ε^-2 pole. The ε^-2 ratio ⅓ for Xa4b01b253d is an exact rational observed to 8e-14, not a derived relation.

## CPU (getrusage, `runs/cpu-ledger.jsonl`)

| work | CPU-s |
|---|---|
| production runs (nominal, high-res, permuted, λ = 4, last-set, λ = 12, λ = 4 high-res) | 3921 |
| lib-request | 138 |
| NinjaRS driver build (incl. a killed −j4 build, 500 s) + run + combine | 3133 |

Not in the ledger: the build of the production binary at a266842, which ran before the ledger existed. The per-graph CPU in `summary-final.json` is the host's run CPU, shared by its three graphs.
