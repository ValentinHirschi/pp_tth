# Review record

**Reviewer.** Claude Opus 5.5, independent account (fresh context, separate account, single-model review acting as release gate).

**Record.** The full record is [`independent-review.json`](independent-review.json), a sanitised copy of the private original: file sha256 `ec1d1963df8d1b2233ce59c5c69a0f594f367df2138c3da62d39417e3d9abe9d`, content sha256 `682801e0bd79eda1f06a66f23594070cda6548056e3deb6282f10fb6ddffb2c9`. Only account labels, the review directory name and private directory paths were removed. The review was written 2026-12-11 00:45 UTC.

**What it reviewed.**
- the producer's stage-2 record (sha256 `73f14d45…`);
- its D206/D382 supplement (`d82fc766…`);
- the soft-box current record (`5580f73a…`).

Its tolerance was pre-registered at 2026-12-10 22:33 UTC, before any own value existed: T = max(3 u_prod, 3 e_mine, 1e-13 G).

**Verdict: PASS-WITH-FIXES.** Every recomputed value (9 graphs, both energies, all configurations) agrees within the pre-registered tolerance. Release after fixes 1–3, with the labels of the release table.

## Fixes and how this package meets them

| rank | finding | fix asked | here |
|---|---|---|---|
| 1 | no per-value central route or uncertainty for items 1–3 and D206/D382 | central = route A (items 1, 2, incl. D206/D382), route C (item 3); u = max(\|A − B\| (item 3: \|B − C\|), own grid check) | done mechanically; `verify.py` re-derives all 608 entries. Item 3 uses route C's own M320 vs M160 grid check. Items 1 and 2 have no graph-level grid check of route A, so u = \|A − B\| there (README, *Central value and uncertainty*) |
| 2 | stale sha256 pins (soft-box record 43122c17, fig8t 4a8c765a, m-currents 6a3d308b) | pin the current files, cite the review for bit-identity | `fixtures/pins.json` pins 5580f73a, 919fc851, 1959ed81 and cites C5 |
| 3 | D206/D382 central route unspecified | central = route A, u = max(\|A − B\|, route-C check) | central A, u = \|A − B\| as the release table states; the route-C check is shipped at current level |
| 4 | shared blocks (F_A, item 3 route B anchor, `xint.py`) | state them in the README | README, *Route independence* |
| 5 | D118/D122 in two files, not bit-identical | build the fixtures only from `fig8-D118-D122.json` | done |
| 6 | Ward controls "twice" and "dropped" are the same test | report three controls | README states three distinct controls |
| 7 | the stage-2 record still names D206/D382 as not reached | take the inventory from stage 2 + supplement | done (`fixtures/release-table.json` → `inventory`) |

## Disclosures: what the review did not meet or did not check

1. **Nothing failed.** No criterion failed.
2. **Unmet by the records, fixed here by selection:** no per-value central route or uncertainty (fix 1).
3. **Stale pins (fix 2).** Three sha256 pins in the stage-2 record no longer verify, because the files were rewritten in place and the old versions are gone. The review re-verified the quoted values bit-identical; the pins themselves cannot be repaired.
4. **Not covered by the review:**
   - item 5 (8 graphs, not claimed);
   - per-graph recomputation of 19 of the 28 claimed graphs. They rest on the two producer routes plus the review's checks of siblings sharing their blocks.
5. **C4, D206/D382 precision at 1 TeV.**
   - The review's value agrees with route A to 1.1e-9 G at 1 TeV (1.6e-15 GeV⁻² at ε⁰) and differs from route B by 2.5e-6 G.
   - Route B carries the error. Its real size, about |A − B|, is well below its own N96-vs-N72 change (2.6e-5 at current level).
   - At 500 GeV, mine − A = 3.6e-8 G. That is consistent with route C's own check (4.3e-8 at current level) and larger than the review's own grid difference (5e-9 G); 500 GeV is near the t t̄ threshold.
   - D382 was not recomputed.
6. **C3, route independence.** See the README: the shared F_A, `xint.py` shared by item-3 route C and the D206/D382 top current, the anchored item-3 route B, D118/D122 as two evaluations, and three distinct Ward controls.
7. **D463** was not recomputed; the identical machinery for D462 was confirmed at both energies at ≤ 0.06 of the stated uncertainty. ε⁰ of D462/D463 at 1 TeV is accepted.
8. **Libraries.**
   - oneloopmaster (C0 and D0 at ε⁰, A0/B0 through ε¹) validated the reviewer's engine.
   - NinjaRS, TIRust and COLLIER were not used, since they stop at ε⁰ and every product needs one-loop pieces at ε¹ or ε².

**Release steward's addition.** With the published uncertainties, D337 at 500 GeV, ε⁰, 2Im differs from the reviewer's value by 1.2 × (u + e_mine), i.e. 1.2e-10 of the block maximum. This is within the pre-registered tolerance (0.42 T), but larger than u alone. See the README, *Independent values*.

**Cost of the review:** 2.13 CPU-h (rusage), 63 runs, local, 4 threads.
