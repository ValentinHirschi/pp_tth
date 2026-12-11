# g g n_l⁰ one-loop products stage 3, batch B2 (28 graphs)

This package holds per-graph values of the **28 graphs** of batch B2: two-loop graphs of g g → t t̄ H (n_l⁰), each the product of two one-loop factors, one of them an 8-sector box. It follows the conventions of batch B1 ([`../gg-nl0-one-loop-products-stage3-batchB1`](../gg-nl0-one-loop-products-stage3-batchB1/README.md)):
- f_G in GeV⁻², 't Hooft–Veltman scheme, Feynman gauge with ghosts, g_s = |g_Htt| = 1;
- graph orders ε⁻⁴…ε¹;
- 8 blocks: μ² = m_t² and 1 GeV², both polarisation references, raw and exp measures;
- the archived 500 GeV point uses m_t = 173.3 GeV, the 1 TeV point m_t = 175 GeV.

**328 of the 336 graph-event-orders are released with label; 8 are withheld.** 23 graphs are released in full (dashboard `complete-with-label`) and 5 partially (`partial-with-label`). Every released value is the producer's value, unchanged.

```bash
python3 -B -I benchmarks/gg-nl0-one-loop-products-stage3-batchB2/verify.py     # 19 checks, 10 negative controls, a few seconds
```

From inside this directory the command is `python3 -B -I verify.py`.

The verifier needs Python 3.8+ and nothing else. It reads this directory and one public file of the repository: the stage-2 events, pinned by sha256. Exit code 0 means:
- every check passed;
- every negative control failed as required;
- `results.json` was regenerated identically.

## Failures first

### Producer

- **Batch B2 stopped at the 35 CPU-h stop rule and was completed under post-stop Amendment 3.**
  - The stop report (`fixtures/producer/out5/batchB2-stop-report.json`) gives these numbers. B2 logged 24.03 CPU-h and stage 3 46.83 CPU-h in total. Finishing as pre-registered would have taken about 27 more CPU-h: B2 would have ended near 51 CPU-h, beyond the 50 CPU-h allowed for B2 + B3.
  - The coordinator chose option 3. The producer wrote **Amendment 3** (`protocol-B-amendment3.redacted.json`) **after the stop and after seeing the partial results**. It is a **post-stop** change, disclosed here.
  - Under Amendment 3, **sublam03 was dropped** for the B2 boxes: 30 of its 32 box runs never ran or were killed. The producer's uncertainty is therefore **u = |B − subN45|** from one variant, smaller than the pre-registered two-variant a_B.
  - No new route or value generation followed the stop. Assembly used only the B-sub, subN45, L and route-A outputs already computed.
- **Single producer route at ε⁻¹..ε¹.** The central value is route B-sub. Library L stops at factor order ε⁰, so it checks graph orders ≤ ε⁻² only.
- **The library is NinjaRS, not oneloopmaster.** L is NinjaRS fed with momentum shifts. It is not oneloopmaster, because of the latter's C0 snapping defect (batch B1 README). The 16 box keys agree with L at ε⁻² to ≤ 1e-9.
- **The producer's sign control is incomplete.** SC-O/SC-L ran for D1334 and D2970 at both events and pass (SC-O 0.0, SC-L ≤ 2.9e-11). D3046 and D3106 were not evaluated: their two-external-leg boxes were killed at the stop.
  - These two graphs carry the label "producer sign control incomplete … sign +1 verified by reviewer".
  - The reviewer's own sign check covers every graph, D3046 and D3106 included: 0 flips.
  - The producer's key-level parity check (50 fkey4 classes) is consistent with that.
- **Poorly determined route-B boxes.** The producer flags boxes whose ε series is poorly determined at higher orders:
  - archived: `d2b46faf7816aab6`, `f3e84345258500a5`;
  - 1TeV: `cd8d3f2c0d2c0381`, `e0c2db2145648907`, `c18f6e3844798517`, `c8297b12cdc0703b`, `df73bb3eabe62014`.

  Factor-level |B − subN45| reaches 1e-2..3 relative at ε⁰..ε²; B − L at ε⁰ reaches 2e-3. Every graph-event-order that contains one of these boxes carries a label naming the box.
- **FL-L fails** for the A2 box d8893e55 at 1TeV. **FL-A fails, by a small margin,** for A2 boxes 0c47b614, 2d3a68ee, d8893e55 at archived and 0c47b614, 2d3a68ee at 1TeV (≤ 7e-11 relative). The graph-event-orders containing these boxes are labelled.
- **Coarse producer u.** At some orders of some graphs u/max|f_G| > 1e-6 (up to 1.3e-03: D3234 1TeV, among the graph-events whose scales are not masked). Each such order is labelled "coarse producer u at this order"; where the reviewer resolves it, the label adds "reviewer finds this u honest".
- **T10/T11 diagnostic: noise floor found, cause not found.** The batch B1 review found the a3 = 0 triangles T10/T11 differing from the reviewer at graph ε¹ at 1 TeV. The producer's T10/T11 diagnostic (`fixtures/producer/out5/diag/t10-summary.redacted.json`) found **no cause within budget**.
  - The high orders of the a3 = 0 triangles carry a **noise floor** of about 2e-8 (ε¹), 2e-6 (ε²) and 2e-4 (ε³) relative. It does not depend on the quadrature N or the expansion depth J, and the variants only sample it.
  - A bias common to all route-B settings is not excluded.
  - The producer's ε¹ statement: the variant spread may not cover the route difference at graph ε¹, and the producer did not inflate u.

### Independent review

- **The reviewer is Claude Opus 5.5 (independent account); it was not a fresh context.** It ran in the **same session** as the **batch B1 review** and as the oneloopmaster on-shell snap audit (review F7).
- **First review (parent):** 245 entries released, 91 withheld.
  - 88 of the 91 had no reviewer value: the reviewer engine has no integrator for the 8 IR-divergent [gttg] boxes above factor ε⁰.
  - **F1:** D3094 1TeV ε⁰ fails R1 (|reviewer−producer|/u = 7.68). The graph contains the poorly determined box e0c2db21. The entry is **withheld**.
  - **F2:** D2840 1TeV ε¹ fails R1 (3.09), the B1 T10 pattern. The entry is **withheld**.
  - **F3:** D2852 archived ε¹ fails R2 by 3–5 % of u (R1 passes). The supplement released it; see below.
  - **F4:** the leading-order ratio reviewer/producer differs from +1 by more than the pre-registered 1e-6 at 1TeV for D3094 and D3117: 0.99979..1.00029. This is a tolerance miss, not a flip. Both are coarse-u graphs.
  - **F5:** in 19 released graph-event-orders, u_producer < |reviewer-producer| for some entries. These pass R2 only through the reviewer's floor. Hence the floor labels.
  - **F6:** for the [gttg] boxes the reviewer's value depends on external libraries (TIRust central, NinjaRS cross-check).
- **Supplement (unified table, binding).** The supplement evaluated the 88 uncovered entries with the reviewer's box numerator contracted with **pySecDec 1.6.6** raw tensor integrals.
  - It was calibrated against TIRust/NinjaRS at factor ε⁻²..ε⁰: 39/39 instances pass, and the controls (−LT, conj LT) fail every instance.
  - It used pySecDec 1.6.6 instead of the preferred AMF route, which offers scalar masters only (U4).
  - Its findings:
    - **U1:** D3310 at archived was not evaluated (registered CPU stop at 4.6 CPU-h). Its ε⁰ and ε¹ are **withheld**.
    - **U2:** for D1340 and D1341 at ε¹, both events, R1 and R2 pass, but 3 e_mine > u_producer in 8–16 of 16 entries, so the check does not resolve the producer's u (the T10/T11 rule). These entries are **withheld**.
    - **U3:** u is independently tested only where 3 e_mine < u_producer: 328 of 1376 supplement entries. Elsewhere the label "use u >= max(u_producer, |reviewer-producer|, 3 e_mine)" applies.
    - **U6:** three dated addenda, each registered before the affected data, changed the calibration rule, the error model and the QMC settings.
    - **U7:** before the supplement, the parent-review scripts had loaded the producer files that contain the 88 values, without printing or comparing them. The supplement states this.
    - **N2:** D2852 archived ε¹ is released with the label "use u >= max(u_producer, |reviewer-producer|) (u_producer understates |reviewer-producer| by up to 5 %)". This decision was registered in the supplement's pre-registration before the supplement data; it is a post-data decision on the parent result. D2840 1TeV ε¹ and D3094 1TeV ε⁰ stay withheld.
- **The supplement's cost log** (`supp/logs/costs.jsonl`) gained 1 line after the supplement record hashed it: the record-writer's own run. The package ships the cited prefix (redacted), and its sha256 is the one the record cites.

## Release table (the reviewer's unified table, binding)

| Status | Graphs | Graph-event-orders | Dashboard |
| --- | --- | --- | --- |
| release with label | 23 | 276 of 276 | `complete-with-label` |
| release with label (partial) | 5: D1340, D1341, D2840, D3094, D3310 | 52 of 60 | `partial-with-label` |
| withheld | — | **8** | |

Withheld graph-event-orders (all 8 blocks each):

| Graph | Event | Order | Reason (the reviewer's, verbatim with the redaction rule; ¦ stands for \| inside this table) |
| --- | --- | --- | --- |
| D1340 | 1TeV | ε^1 | WITHHOLD (T10/T11 item c, Addendum 3): R1 and R2 pass but the check is not resolving in 16 of 16 entries (3 e_mine up to 1.9e-02 max¦f_G¦ vs u_producer up to 1.7e-04); B1 T10 discrepancies were at 1e-10..1e-9 max¦f_G¦; not resolvable at reviewer precision. |
| D1340 | archived | ε^1 | WITHHOLD (T10/T11 item c, Addendum 3): R1 and R2 pass but the check is not resolving in 8 of 16 entries (3 e_mine up to 1.8e-03 max¦f_G¦ vs u_producer up to 6.2e-02); B1 T10 discrepancies were at 1e-10..1e-9 max¦f_G¦; not resolvable at reviewer precision. |
| D1341 | 1TeV | ε^1 | WITHHOLD (T10/T11 item c, Addendum 3): R1 and R2 pass but the check is not resolving in 16 of 16 entries (3 e_mine up to 1.8e-03 max¦f_G¦ vs u_producer up to 1.7e-06); B1 T10 discrepancies were at 1e-10..1e-9 max¦f_G¦; not resolvable at reviewer precision. |
| D1341 | archived | ε^1 | WITHHOLD (T10/T11 item c, Addendum 3): R1 and R2 pass but the check is not resolving in 12 of 16 entries (3 e_mine up to 1.9e-04 max¦f_G¦ vs u_producer up to 1.6e-04); B1 T10 discrepancies were at 1e-10..1e-9 max¦f_G¦; not resolvable at reviewer precision. |
| D2840 | 1TeV | ε^1 | WITHHOLD: R1 (¦reviewer-producer¦ > 3u) fails in 3 of 16 entries; worst mt¦helicity_ref_top¦raw Re: ¦reviewer-producer¦/u = 3.09, ¦reviewer-producer¦/max¦f_G¦ = 1.8e-09. T10/T11 graph at eps^1, 1TeV (item c, open item t10-eps1-1tev-cause-unknown): withheld exactly as in B1. |
| D3094 | 1TeV | ε^0 | WITHHOLD: R1 (¦reviewer-producer¦ > 3u) fails in 1 of 16 entries; worst 1¦helicity_ref_top¦raw Im: ¦reviewer-producer¦/u = 7.68, ¦reviewer-producer¦/max¦f_G¦ = 1.6e-06. |
| D3310 | archived | ε^0 | WITHHOLD: box instance not evaluated within the 5 CPU-h budget (registered stop rule at 4.6 CPU-h); no independent reviewer value at this order. |
| D3310 | archived | ε^1 | WITHHOLD: box instance not evaluated within the 5 CPU-h budget (registered stop rule at 4.6 CPU-h); no independent reviewer value at this order. |

The columns of the per-graph table below are:
- factors: the reviewer's factor classes;
- floor orders: graph-event-orders labelled max(u_producer, |reviewer-producer|, 3 e_mine) / max(u_producer, |reviewer-producer|);
- poorly determined boxes: as named in the labels.

| Graph | Stable id | Factors | Status | Withheld | Floor orders | Poorly determined boxes | Producer sign control | Dashboard |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| D1334 | `a94411a66cb9e8c5c95d2fdaaf5a86ea` | T09 + T30 | release with label | — | 6 / 0 | — | — | `complete-with-label` |
| D1336 | `a462d7a73a096bcd93473a2922017eba` | T12 + T27 | release with label | — | 6 / 0 | c18f6e38 | — | `complete-with-label` |
| D1340 | `d79395aeb9d7a5651032b3f5539e5fde` | T11 + T28 | release with label (partial) | 1TeV ε^1; archived ε^1 | 4 / 0 | d2b46faf | — | `partial-with-label` |
| D1341 | `b408f846eb3c39ad7c9db34c72c3663e` | T10 + T29 | release with label (partial) | 1TeV ε^1; archived ε^1 | 4 / 0 | — | — | `partial-with-label` |
| D2830 | `796363946bb69fd2ad3bb24c21a51767` | T10 + T36 | release with label | — | 0 / 0 | f3e84345 | — | `complete-with-label` |
| D2833 | `e44f25c37e4bfe26870920c66a03a7c7` | T15 + T28 | release with label | — | 4 / 0 | d2b46faf | — | `complete-with-label` |
| D2840 | `780ae62cd84f4b7ce4f05e8c286d92a5` | T10 + T35 | release with label (partial) | 1TeV ε^1 | 0 / 1 | — | — | `partial-with-label` |
| D2842 | `eca90576a9f70612247fede55a7a54bb` | T03 + T50 | release with label | — | 4 / 2 | df73bb3e | — | `complete-with-label` |
| D2852 | `ee57de0e2102536eb031490fc18d9a3b` | T09 + T38 | release with label | — | 0 / 2 | — | — | `complete-with-label` |
| D2853 | `d7f3cb31528828fcfbcfeedb948bfee1` | T09 + T37 | release with label | — | 0 / 0 | — | — | `complete-with-label` |
| D2856 | `53de9a0d46cbf4d66b5a36853b7396ef` | T04 + T49 | release with label | — | 4 / 2 | — | — | `complete-with-label` |
| D2858 | `a4d873b94beb023c6f3435c409779319` | T16 + T27 | release with label | — | 4 / 0 | c18f6e38 | — | `complete-with-label` |
| D2950 | `29d86cc90ee30e4011a0f58b49901a21` | T08 + T28 | release with label | — | 4 / 0 | d2b46faf | — | `complete-with-label` |
| D2970 | `2e3662ccf2dffb36a6dd5f5d35d0cf9f` | T01 + T50 | release with label | — | 4 / 2 | df73bb3e | — | `complete-with-label` |
| D3006 | `21a00e50fcb197b6f3961a252100116b` | T07 + T27 | release with label | — | 3 / 0 | c18f6e38 | — | `complete-with-label` |
| D3046 | `145bc5c97e805eaa602067d7183ca5e3` | T02 + T49 | release with label | — | 4 / 2 | — | incomplete (reviewer-checked) | `complete-with-label` |
| D3094 | `31e19daccab730d4f3fd84f325e12729` | T12 + T32 | release with label (partial) | 1TeV ε^0 | 0 / 0 | e0c2db21 | — | `partial-with-label` |
| D3097 | `16b4ce0327f7d2287f74f4a4953b3a71` | T13 + T30 | release with label | — | 4 / 0 | — | — | `complete-with-label` |
| D3104 | `1fd090758de4406e1318b3644498c767` | T12 + T31 | release with label | — | 0 / 2 | — | — | `complete-with-label` |
| D3106 | `39083487b2db207460b088032b2c2465` | T03 + T52 | release with label | — | 2 / 1 | cd8d3f2c | incomplete (reviewer-checked) | `complete-with-label` |
| D3116 | `c78ca2a6feac23e8a8e8097e8beaf425` | T11 + T34 | release with label | — | 0 / 1 | — | — | `complete-with-label` |
| D3117 | `28bd14e7092fe01e940d29ad555a8733` | T11 + T33 | release with label | — | 0 / 0 | c8297b12 | — | `complete-with-label` |
| D3120 | `80d868abb9edea4023020d19f0dfe2b9` | T04 + T51 | release with label | — | 4 / 2 | — | — | `complete-with-label` |
| D3122 | `15752fa7de66ffae4370663d9c6f4c3b` | T14 + T29 | release with label | — | 4 / 0 | — | — | `complete-with-label` |
| D3214 | `0ed32164ed470e6ac91d8f99d2183c23` | T06 + T30 | release with label | — | 4 / 0 | — | — | `complete-with-label` |
| D3234 | `73d12a2414c75d08aec1ae0d941ee789` | T01 + T52 | release with label | — | 2 / 1 | cd8d3f2c | — | `complete-with-label` |
| D3270 | `1b9aabfd476252107923b40cfda6dc95` | T05 + T29 | release with label | — | 4 / 0 | — | — | `complete-with-label` |
| D3310 | `fb99198eae0b1c1c950854131f16ca85` | T02 + T51 | release with label (partial) | archived ε^0; archived ε^1 | 2 / 2 | — | — | `partial-with-label` |

### Labels

`fixtures/release-table.json` carries the reviewer's labels for every graph, event and order, **verbatim** with the redaction rule applied. The rule renames the reviewer's notation as follows:

| Reviewer's notation | In this package |
| --- | --- |
| u of the producer | `u_producer` |
| reviewer value minus producer value | `\|reviewer-producer\|` |
| the two roles | "producer", "reviewer" |

The labels are:
- post-stop Amendment 3 (sublam03 dropped);
- single producer route at ε⁻¹..ε¹ (library L checks only to ε⁻²);
- the reviewer's check route: reviewer engine, or the [gttg] box via TIRust/NinjaRS raw tensor integrals, or the supplement's pySecDec 1.6.6 raw tensor integrals;
- coarse producer u;
- poorly determined box (key named);
- small FL-A or FL-L failure;
- producer sign control incomplete (D3046, D3106);
- structural zero;
- the mandatory uncertainty floors:
  - "use u >= max(u_producer, |reviewer-producer|)";
  - "use u >= max(u_producer, |reviewer-producer|, 3 e_mine)".

Each graph also carries graph-level label classes, the union over its orders:
- post-stop Amendment 3: sublam03 dropped; producer u = |B - subN45|
- single producer route (B-sub) at graph orders eps^-1..eps^1; library L (NinjaRS) checks only to eps^-2
- reviewer check: [gttg] box via reviewer numerator x TIRust/NinjaRS raw tensor integrals
- reviewer check: [gttg] box via reviewer numerator x pySecDec 1.6.6 raw tensor integrals (supplement)
- reviewer check: reviewer engine (integrate_poly box, coll0 triangle)
- reviewer check: R1 only (R2 failed by <= 5 % of u), released by the supplement's registered post-data decision
- uncertainty floor: u >= max(u_producer, |reviewer-producer|, 3 e_mine) at the flagged orders
- uncertainty floor: u >= max(u_producer, |reviewer-producer|) at the flagged orders
- coarse producer u at some orders (u/max|f_G| > 1e-6)
- producer sign control incomplete (killed at the stop); sign verified by the reviewer
- contains a poorly determined producer box (see the per-order labels for the key)
- contains a box with a small producer FL-A failure
- contains a box with a producer FL-L failure at 1TeV
- structural zeros at some orders (both sides exactly 0)

## Values and uncertainty

`fixtures/release-values.json` holds, per graph, event and block, 6 orders each of the following fields:
- **value**: the producer's route B-sub central, **unchanged**. It is equal bit for bit to the producer's `graphs/B2-B-<event>-sub.json`, `cmp/B2.json` and `release/batchB2-values.json`.
- **u_producer**: the producer's u = |B − subN45| per complex value (Amendment 3), **unchanged**. The verifier recomputes it from the shipped variant files to 2.6e-16.
- **u**: the labelled uncertainty.
  - Where the reviewer's label at that graph-event-order says "use u >= max(u_producer, |reviewer-producer|, 3 e_mine)" (77 graph-event-orders), u = max(u_producer, |reviewer-producer|, 3 e_mine).
  - Where the label says "use u >= max(u_producer, |reviewer-producer|)" (20), u = max(u_producer, |reviewer-producer|).
  - Everywhere else u = u_producer.

  Here |reviewer-producer| = max(|Re|, |Im|) of the reviewer's value minus the producer's, per complex value. The reviewer's value is the supplement's where the table's source is the supplement, else the parent review's. The floor raises u in 644 complex values. It is applied **mechanically**, from shipped reviewer values. It is the only change to the producer's numbers, and it never touches a value.
- **G**: the reviewer's normalisation max|f_G| per block, null where it is attained at a withheld order (see below).
- **G_released**: the maximum over released orders.

The verifier checks the following:
- no released value is a reviewer value: the control that swaps in one reviewer value must fail;
- the 64 withheld complex values are null;
- the exp/raw and μ-scaling identities hold at released orders;
- every statistic of the unified table is reproduced from the shipped reviewer values, B-sub and u_producer: max d/u, d/G, d/T1, 3e/G, u/G and the resolving counts, to 3.5e-16;
- R1 and R2 hold for every released entry, except R2 at D2852 archived ε¹, with exactly the failing entries the review lists.

## Withheld entries are absent (masking)

The 8 withheld graph-event-orders are **not released**. They do not appear in the release values. Every shipped file that carries per-order values is a **masked** copy, with the withheld values set to null. These are:
- the producer's B-sub, subN45 and L files;
- `cmp/B2.json` and `release/batchB2-values.json`;
- the reviewer's value and negative-control files of the 7 graph-events concerned.

Each masked copy names its original's sha256, and the verifier checks that the nulls sit exactly at the withheld entries.

For D1340 1TeV, D1340 archived, D1341 1TeV, D1341 archived, D2840 1TeV, D3310 archived, the block maximum max|f_G| is attained at the withheld order in nearly every block. That maximum is the withheld value's modulus, and the released u would give it back from any max|f_G|-normalised statistic. So for these graph-events the following are null in the masked copies, the record extracts and the release table:
- G;
- the producer's max_abs_f and relative-u scales;
- the reviewer's *_over_G and d/T1 statistics.

For those graph-events the verifier compares only the G-free statistics (d/u, resolving counts) and checks R1/R2 with the smaller G_released, which is conservative. The verbatim labels and withholding reasons keep their 2-digit "max|f_G|" numbers.

A scan before release compared every number in every package file against the |Re|, |Im| and modulus of every withheld value: 1078 numbers, covering producer B-sub, subN45 and L and the reviewer's values and controls. It found **0 exact and 0 near (1e-7 relative) matches**.

## Independent review

- **Reviewer:** Claude Opus 5.5 (independent account; not fresh context); the same session also ran the batch B1 review.
- **Method:**
  - bubbles, triangles and [ttgt] boxes come from the reviewer engine (integrate_poly; coll0 for the a3 = 0 triangles);
  - [gttg] boxes use the reviewer's numerator contracted with raw tensor integrals from TIRust (central) and NinjaRS (cross-check) at factor ε⁻²..ε⁰;
  - the supplement uses pySecDec 1.6.6 at higher factor orders.
- **Independence:** none of the producer's code was run. The reviewer read only value files and the producer's u.
- **Rules (pre-registered):** R1 |reviewer−producer| ≤ max(3u, 3 e_mine, 1e-12 G); R2 |reviewer−producer| ≤ max(u, 3 e_mine, 1e-12 G). Release with label requires both. At T10/T11 ε¹ the check must also resolve u (3 e_mine < u). An entry the reviewer did not evaluate is withheld.
- **Sign:** 0 flips over 448 blocks. The negative controls (box × −1, box conjugated) fail at the leading order of every block, and in 1336/1336 and 1332/1332 biting supplement entries.
- **Shipped evidence:**
  - pre-registrations, redacted: `fixtures/review/prereg/PREREG.redacted.md` and `fixtures/review/supp/prereg/PREREG-SUPP.redacted.md`;
  - hash chains;
  - kmax files;
  - the reviewer's value files (byte-exact, or masked where a withheld order is concerned);
  - parse, audit and library-validation evidence;
  - comparison and assembly sources;
  - cost logs.

## Provenance and redaction

- **Producer record.** All 1279 files it cites, and its pins, still have their cited sha256.
- **Review and supplement records.** Every evidence file they hash still has that sha256, except the one appended log line described above.
- **Shipped copies.** There are 339: 281 byte-exact, 40 masked, 1 masked and redacted, 17 redacted. Each copy names its original's sha256, and the verifier checks byte-exact copies against the records' citations.
- **Not shipped.** Files not shipped are listed in `fixtures/provenance.json` with the reason:
  - the reviewer's 2 MB comparison-row files carry the withheld values; the verifier recomputes their statistics;
  - factor-level working directories;
  - record writers with private paths.
- **Redaction.** `fixtures/records/` holds the producer's record, the review and the supplement as public extracts: the whole record, every string passed through a fixed redaction rule, with numbers nulled by the mask rule, and the full record's sha256. The rule maps private paths, worker directories and quota-receipt names to placeholders, and account labels to roles. It is stated in each extract.

## Files

| File | Content |
| --- | --- |
| `fixtures/release-values.json` | per graph, event and block: value, u_producer, u, G, G_released (withheld: null) |
| `fixtures/release-table.json` | 28 graphs: stable id, status, dashboard status, withheld entries, graph-level labels; per event and order: decision, verbatim labels, floor, reviewer statistics |
| `fixtures/identity.json` | dashboard rows of the 28 graphs at the parent commit; no name or id collision |
| `fixtures/producer/out5/` | the producer's files: B2 graph files (masked), cmp/B2 and values file (masked), protocol and amendments, stop report, notes, T10 summary, key checks, sign-control sample |
| `fixtures/review/` | the review's and supplement's pre-registrations (redacted), hash chains, kmax, reviewer value files, evidence and sources |
| `fixtures/records/*.json` | public extracts of the producer's B2 record, the review and the supplement |
| `fixtures/provenance.json` | record pins, cited files, shipped copies (how, original sha256), mask rule, scan, files not shipped |
| `verify.py`, `results.json` | standard-library verifier and its regenerated output |
| `MANIFEST.sha256` | sha256 of every package file except `results.json` |

## Checks and negative controls

The checks are listed in `verify.py`'s docstring. The negative controls are:
- **one withheld entry shipped** (withheld must fail);
- **a producer value replaced by the reviewer's value** (central_route and producer_not_reviewer must fail);
- a corrupted value;
- **the floor dropped at one entry** (u_rule must fail);
- u_producer altered;
- **one masked value unmasked** (withheld and pins must fail);
- **one label dropped** (labels must fail);
- the sign of one graph flipped;
- one reviewer value changed;
- an account label in a file (hygiene must fail).

Each must fail for its stated reason, and `results.json` records how.

Graphs: D1334, D1336, D1340, D1341, D2830, D2833, D2840, D2842, D2852, D2853, D2856, D2858, D2950, D2970, D3006, D3046, D3094, D3097, D3104, D3106, D3116, D3117, D3120, D3122, D3214, D3234, D3270, D3310.
