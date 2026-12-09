# Numerator-rank-3 words of native masks 158 and 94: sparse five-invariant reduction

Campaign `rank3-five-invariant-158-tPV2f0IF`. Local only: no board, Git, cluster or subagents. Python ran with `-B`.
`CARGO_BUILD_BUILD_DIR` was not touched. The rank ≤ 2 campaign `five-invariant-s94-158-1ghWpD0n` and the tracked
`reduction/cluster` modules are used **read-only** (its certified whole-sector denominators `cert-158`, h survey,
recorded Laporta plans and evaluator); nothing there was regenerated or edited.

Each object maps a native word w onto the published literal T1 rows r of its sector,

    word = Σ_r b_{w,r} T1[r]/root_r,     b_{w,r} = N_{w,r}(z) / (scale · D_eps(ε) · D_kin(s, t13, t23))

as an **exact rational function of ε, s, t13, t14, t23, t24 and h = m_H²/m_t²** (m_t² = 1), all kept distinct.

## Summary

* **Mask 158, all 171 numerator-rank-3 words** (previously unreconstructed) and **mask 94, all 171**: lossless exact objects
  over Q in ε, s, t13, t14, t23, t24 and h. That is 9.52 M + 24.7 M terms with ≤ 39 / ≤ 53-bit integers. Every word passes the
  full held-out suite (§4, §7, §8). A five-word representative set for 158 (A–E, §1) was built first and also cross-checked
  against an independent dense reconstruction (A, B).
* **Route:** certified known denominators, a crossing/variable-separation change to adapted invariants (a1, a2, a3) whose
  total degree equals the ptbar (158) / pt (94) rank, and lower-set (sparse-grid) interpolation with holdouts. Words are
  grouped on a shared probe set. The mask-158 block needs 429 136 probe points per prime instead of 6.8e7 (per-word dense) or
  3.6e6 points with a 40 GB array (block dense). Matched single-word measurements: B is 13× cheaper in CPU and 3× in memory
  than the dense code (§6).
* **Physical:** 500 GeV contractions in both all-spin flavour projections with both stored boundaries. They are identical to
  the archived-map kernels and are **overlaps**, not increments (§5, §7, §8).
* **Boundary for the rest:** the 285 rank ≥ 4 words per mask have measured degrees and exact lower-set counts. A
  reconstruction is estimated at 15–30 CPU-h and is memory-bound (≈ 41 GB of probe values), so it was not started (§9).

## 1. Selection (stable IDs, fixed-event weights) — `out/survey3-158.json`

All 171 numerator-rank-3 words of mask 158 (of the 456 not covered by rank ≤ 2) were ranked by their own exact
500 GeV Born-projection contribution W_{w,c}·I_w (archived exact 500 GeV map, T1 bank boundary s4, both all-spin
flavour projections). 115 dotted words are physically populated; the 56 undotted words give |contribution| ≤ 4.5e−14 GeV⁻² (dotted words: ≥ 3.2e−7)
(negligible at 500 GeV, though not structurally zero). The five representative words (native word = stable ID):

| | word | numerators | ptbar rank (h, t14, t24 degree) | 500 GeV finite raw interference, n_l¹ / n_l⁰ (GeV⁻²) | why |
|---|---|---|---|---|---|
| A | [0,1,2,1,2,0,−1,1,0,0,−2] | d7·Z² | 1 | −5.692e−4 / −9.624e−3 | largest of all 171 in both flavours; genuine h and ptbar dependence |
| B | [0,1,1,1,3,0,−2,1,0,−1,0] | d7²·k·p̄t | 3 (h³) | −2.266e−5 / −1.240e−4 | largest ptbar-rank-3 word; hardest case |
| C | [0,1,2,1,2,0,−2,1,0,0,−1] | d7²·Z | 2 | −2.002e−4 / −1.392e−3 | largest ptbar-rank-2 word |
| D | [0,1,2,1,2,0,0,1,−1,0,−2] | k·pt·Z² | 0 (h-independent) | +5.500e−5 / +8.121e−3 | 2nd largest overall |
| E | [0,1,2,1,2,0,0,1,0,−1,−2] | k·p̄t·Z² | 1 | −4.091e−4 / −7.041e−3 | 3rd largest overall |

These single-word numbers are **overlaps** with the existing fixed-chart physical contribution of mask 158 (every
word is already in the archived 500 GeV map); they are not new increments.

## 2. Structure exploited before interpolation

* **Known factors.** Per-entry denominator exponents are the rank ≤ 2 campaign's whole-sector certified ones (`cert-158`,
  rank-3 entries included). For 158 they depend on s, t13, t23 and ε only.
* **Variable separation / crossing.** p̄t enters the 158 integrand only through d7 and k·p̄t, i.e. through
  a1 = 2p1·p̄t = 1−t14, a2 = 2p2·p̄t = 1−t24, a3 = 2pt·p̄t = h+2−s−t13−t14−t23−t24 (and p̄t² = 1). In adapted
  coordinates z = (ε, a1, a2, a3, s, t13, t23) the numerator's total (a1, a2, a3) degree is **measured** to equal the ptbar
  rank, for all 171 words. h, t14, t24 are recovered exactly by t14 = 1−a1, t24 = 1−a2, h = a3+s+t13+t23−a1−a2. The
  s degree drops in adapted coordinates (h absorbed), and the adapted objects have 0–42 % fewer terms (31 % and 35 % over the 158 and 94 blocks) than their
  expansions in the original variables (B: 217 475 vs 310 294).
* **Degrees.** Per entry, measured on 11 lines in adapted coordinates (7 coordinate lines, rational-total, a-total,
  kinematic-total, two joint lines with ε). Both joint lines agree for every entry. An independent second set of lines
  (shared for all 171 words, different prime) reproduced the A–E degrees exactly.
* **Lower-set (sparse-grid) interpolation.** N is interpolated on the union over entries of
  {k : per-axis and all total-degree bounds of the entry}, a lower set of a random tensor grid: unisolvent, with exact
  Newton divided differences along each axis followed by a Newton → monomial change (`src/lowerset.py`, self-tested).
  Every coefficient outside an entry's own set must vanish; every degree must be attained; 40 random off-grid holdout
  points per run must be reproduced exactly; otherwise the run fails.

## 3. Five reconstructed words (lossless over Q) — `out/obj/<wid>.json.gz`

| | terms (adapted / original vars) | max int bits | fit primes (+1 verify, +2 holdout) | probe points per prime: lower set / adapted tensor box / original dense | per-prime wall (probes, 8 workers) |
|---|---|---|---|---|---|
| A | 5 125 / 6 446 | 14 | 1 | 2 432 / 9 408 / 26 880 | 3.7–5.9 s |
| B | 217 475 / 310 294 | 27 | 2 | 124 362 / 829 440 / 1 747 200 | 67–78 s |
| C | 53 297 / 69 229 | 20 | 2 | 25 460 / 120 285 / 259 200 | 29–30 s |
| D | 523 / 523 | 9 | 1 | 258 / 500 / 2 160 | 3–4 s |
| E | 3 576 / 6 184 | 15 | 1 | 2 296 / 10 752 / 34 560 | 6.5–7 s |

Fit primes 2147482951, …949, …943, …937, …921 (unused by the rank ≤ 2 campaign); holdout primes 2147482819, 2147482817;
alternate-elimination prime 2147482801; degree primes 2147482873 / 2147482867.

## 4. Validation (all hard checks passed, `out/validate/<wid>.json`)

| check | A | B | C | D | E |
|---|---|---|---|---|---|
| independent random rational chart + random h + random ε, scalar exact pipeline over Q (2 points) | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| paper1 chart (h = 1562500/3003289), exact over Q at ε = 1/7, −3/11 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| archived exact 500 GeV map (h = binary64 value), identical as rational functions of ε | 8/8 | 8/8 | 8/8 | 8/8 | 8/8 |
| alternate X/Y Laporta elimination order, 12 random points incl. random h, prime 2147482801 | 96/96 | 96/96 | 96/96 | 96/96 | 96/96 |
| expansion to (ε, h, s, t13, t14, t23, t24): per-variable degrees = certified cert-158 degrees and h-survey degree; values equal | yes | yes | yes | yes | yes |
| held-out primes (fresh probes at 60 random points each, 2 primes) | 0 mismatches | 0 | 0 | 0 | 0 |
| independent dense tensor reconstruction in original coordinates (rank ≤ 2 `recon.py`, same prime): identical support and residues | 6 446/6 446 | 310 294/310 294 | – | – | – |
| mutations: coefficient +1, kinematic exponent +1, ε exponent −1, sign flip — caught by random-Q **and** archived-500 checks | all | all | all | all | all |
| fixed h is wrong: object at paper1 h on the 500 GeV chart differs from the archived map | 8 rows | 8 rows | 8 rows | n/a: D is h-independent, and 0 rows differ, as expected | 8 rows |

Zero rows: A–E have all 8 rows nonzero; for every word the validator also requires rows absent from the object to be exactly zero
in the scalar pipeline (5 of the 171 rank-3 words have one structurally zero row). D (ptbar rank 0) carries neither λ nor G in any row. **Sheet/branch:** b is rational. The only root among the word rows is sqrtG4 on row 16; at a random chart its
radicand equals the certified factor λ = (t13+t23−2)²−4s exactly. The physical principal-sheet values agree with the stored
physical roots (asserted by `sector94_158_physical.physical_roots`).

**Negative controls (degree assumptions are tested, not assumed).** Re-running A with one bound deliberately lowered by
one always fails: t23 (80 holdout mismatches), a-total (320), joint (80), ε (200) (`out/res-drop-*`).

**Certified failure boundary (generic-kinematics test).** On exact rational points of the denominator surfaces
λ = 0 (s = 961/900), G = (1−t13)(1−t23)−s = 0 (s = 14/15) and 1−t23−s = 0, the native pipeline is non-generic. Its recorded
pivot plan breaks with "replay pivot changed". Exactly the object rows that carry that factor have a vanishing
denominator there (λ: rows 2, 3, 4, 16; G: 2, 4, 7, 8, 16, 51, 52; 1−t23−s: 2, 3, 7, 8 for A). The objects are valid off
these surfaces and off the ε poles of the Γ-function prefactors. At a generic chart (word A), the native pipeline fails at
ε = 0, ±1/2 (ZeroDivisionError in the Γ-ratio prefactors) and at ε = 1/3, where the pivot plan changes. The certified ε
denominator factors of the objects contain ε, 1±ε, −1+2ε, −1+3ε, … . The validators therefore draw ε with large prime
denominators (97…113).

## 5. Physical contraction at 500 GeV (overlaps, not increments) — `out/physical-ABCDE.json`

Object restricted to the 500 GeV chart, Born-first kernels formed exactly over Q in both all-spin flavour projections
(n_l¹ = D0937+D0939 per light flavour, n_l⁰ = D0496), **identical** to kernels from the archived map, folded with the
transported T1 rows from **both** stored boundaries:

| words | n_l¹ raw s4 | n_l¹ raw s0 | n_l⁰ raw s4 | n_l⁰ raw s0 | max \|s4−s0\| / combined bound |
|---|---:|---:|---:|---:|---|
| A | −5.69183793963570538e−4 | −5.69183793963570538e−4 | −9.62421446104891591e−3 | −9.62421446104891591e−3 | 5.0e−24 / 9.7e−20 |
| B | −2.26611e−5 | (equal to 1e−27) | −1.23989e−4 | (equal) | 5.5e−27 / 4.0e−21 |
| A+B+C+D+E | −1.14612638414576406e−3 | −1.14612638414576406e−3 | −1.00600717161450583e−2 | −1.00600717161450583e−2 | 4.6e−24 / 9.1e−20 |

No kernel needs canonical weight 5. Sheet controls bite: conjugated masters change the projections by 116–171 %, a flipped
root sign by 15–200 %. paper1: raw word integrals from the paper1 T1 bank, s4 and s0 within bounds for every word and order.

## 6. Timings and memory (shared login node, load average 150–520 on 384 cores)

**Matched dense vs sparse (same word, same prime, same evaluator, 8 workers; `out/dense/`):**

| task | method | probe points | wall | CPU (user+sys) | peak RSS (largest child) |
|---|---|---:|---:|---:|---:|
| word A, 1 prime | dense tensor, original coords (rank ≤ 2 recon.py) | 26 880 | 15.9 s | 88.5 s | 107 MB |
| word A, 1 prime | lower set, adapted coords | 2 432 (+40 holdout) | 6.4 s | 10.1 s | 100 MB |
| word B, 1 prime | dense tensor, original coords | 1 747 200 | 840.7 s | 6 135.6 s | 732 MB |
| word B, 1 prime | lower set, adapted coords | 124 362 (+40) | 86.6 s | 463.6 s | 231 MB |

Per-prime stage split for B (lower set): setup 1.6–14 s, probes 67–78 s, interpolation 1.0–1.3 s, checks 2–29 s. Dense B:
probes 783 s, denominators 29 s, interpolation 24 s. Probe cost is ≈ 4.7 ms per point and almost independent of the number of
words evaluated together (1 / 10 / 50 / 171 words: 4.7 / 4.6 / 5.0 / 6.6 s per 1000 points), which is used in §7.

Other stages (A / B): degree survey 4.2 s (672 probes) / 4.7 s; lift 0.1 / 2.8 s; holdout primes 6.5 / 83 s; full
validation 17 / 78 s. Physical (A–E): weights 0.56 s, object load 0.30 s (all five), **chart specialisation** cold / warm
repeat A 0.063 / 0.065 s, B 4.26 / 3.55 s, union 4.99 / 5.22 s (pure-Python Fractions; no cache). Archived map read 0.17–0.48 s.
**Boundary banks used separately:** 500 GeV T1 bank load 5–8 ms, kernels (object + archived, both flavours) 11–78 ms, transport
and interference 30–60 ms; paper1 bank setup 0.11–2.1 s, transport 3–5 ms.

## 7. The complete rank-3 block of mask 158 (all 171 words), lossless over Q — `out/obj-all/`

After the five words had passed every check, the same method was run on **all 171 numerator-rank-3 words** of mask 158.
This includes the 56 undotted words, which are negligible at 500 GeV. Because the per-point probe cost hardly depends on the number of
words, the words were grouped (`src/group3.py plan`, greedy by ptbar rank and lower-set size, memory cap 700 MB per group).
Each group shares one probe set, the union of its words' lower sets. Every entry is still checked against its own lower set
and against 40 off-grid holdouts.

| group | words (ptbar rank) | entries | union lower set | Σ per-word lower sets | adapted tensor box | Σ per-word dense, original coords |
|---|---|---:|---:|---:|---:|---:|
| g00 | 120 (48×0, 58×1, 14×2) | 955 | 46 384 | 803 321 | 432 432 | 9.2e6 |
| g01 | 37 (31×2, 6×3) | 296 | 148 822 | 2 064 471 | 1 354 752 | 2.7e7 |
| g02 | 14 (14×3) | 112 | 233 930 | 2 371 806 | 1 881 600 | 3.1e7 |
| **all** | **171** | **1 363** | **429 136 per prime** | 5 239 598 | – | 6.8e7 |

For comparison, the rank ≤ 2 code's block-wide dense tensor (block maxima ε 6, h 3, t14 3, t24 3, s 16, t13 13, t23 19) would need
3.6e6 points per prime and a 1 363-entry value array of 39.6 GB. That is the "prohibitive dense grid", which was **not** run.

**Result.** 171/171 words lifted over Q with 9 517 434 terms in total (13 839 860 after expansion to the original variables).
The largest integer has 39 bits. Fit primes per word: 1 (29 words), 2 (126), 3 (16), each verified on one further prime.
Two held-out primes gave 0 mismatches. The objects total 52.8 MB gzip, and every per-entry and holdout check passed for
every group and prime. The A–E objects from this independent grouped run (different grid, lower set and fit primes) are
**identical** to the per-word ones.

**Validation of all 171 words** (`out/validate-all/`, same suite as §4): **171/171 pass every hard check.** The suite
covers random rational charts with random h and ε over Q, paper1 over Q, identity with the archived exact 500 GeV map,
the alternate elimination order mod 2147482801, original-variable degrees equal to cert-158 and the h survey, root radicand
= λ, all mutations caught, failure-boundary surfaces, and the h-control where applicable. 48 words are h-independent:
their ptbar rank is 0 and they carry no a3 dependence, consistent with an unchanged value at paper1 h. 5 words have one
structurally zero row. Total validation CPU time is 4 257 s (max 128 s for one word).

**Physical contraction of the whole block at 500 GeV** (`out/physical-block158.json`): the kernels are identical to those
from the archived map for all 171 words and for the union, in both flavours.

| 171 rank-3 words of mask 158 (overlap, not an increment) | s4 | s0 |
|---|---:|---:|
| n_l¹ (D0937+D0939, per light flavour) raw finite, GeV⁻² | −9.7376757081754051e−4 | −9.7376757081754051e−4 |
| n_l¹ with exp(2γ_E ε) | +2.7524002819665199e−4 | +2.7524002819665199e−4 |
| n_l⁰ (D0496) raw finite | −5.7015441130288318e−3 | −5.7015441130288318e−3 |
| n_l⁰ with exp(2γ_E ε) | +7.8420438615639992e−3 | +7.8420438615639992e−3 |

The differences are |s4−s0| = 1.9e−24 (n_l¹) and 1.9e−23 (n_l⁰), inside combined bounds of 2.4e−20 and 2.9e−19. The union kernel
needs no canonical weight 5. Sheet controls: conjugated masters change the projections by 95 % and 171 %, a flipped root sign
by 819 % and 1527 %. paper1: all 171 words lie within the s4/s0 transport bounds at every order.

**Caveat on single-word numbers.** For 24 dotted words the kernel of the isolated word has ε⁻⁵ terms, so its isolated
finite part would need T1 at canonical weight 5, which the banks do not contain. Their single-word values in
`out/survey3-158.json` and in `per_word` are therefore incomplete. These terms cancel in sums: the sum of all 171 per-word
values equals the union value to 1e−21. None of A–E is affected (0 weight-5 entries). The rank ≤ 2 block's 124-word
overlaps (rank ≤ 2 campaign README) plus this disjoint 171-word block give a 295-word partial sum of n_l¹ +3.97e−5 and
n_l⁰ +6.086e−2 GeV⁻² (raw). This is also an overlap, not an increment.

**Block timings (per prime, 3 groups, 10 workers each, shared node).** Probes 202–221 s in total. The interpolation was
first 468–1 394 s, single-threaded with column gathers. After the points-major rewrite of `LowerSet.interpolate` it took
96 s; that rewrite reproduces earlier residues bit for bit (A, C). Checks/write took 43–491 s. Setup took 24–364 s: the
per-word lower sets are rebuilt each prime, which a cache would avoid. CPU time was 2 159–3 452 s per prime and the largest
peak RSS 1.8 GB (group parent; workers ≤ 0.34 GB). Lift of all 171 words took 225 s, the two holdout primes 87–143 s.
Whole-block physical: object load 13 s, chart specialisation 146 s cold and 152 s warm repeat (pure Python, no cache),
kernels 1.7 s, transport 0.04 s, 704 s in total including per-word and paper1 runs. Each prime of the 158 block cost about
2 200–3 500 CPU-s. The measured dense single-word B alone cost 6 136 CPU-s for one prime.

## 8. Mask 94 (all 171 rank-3 words) — `out94/`

The same pipeline, mask-parametric (`RANK3_MASK=94`), was run on all 171 rank-3 words of mask 94. In mask 94 the top momentum
pt enters through d8 and k·pt, so the adapted coordinates are a1 = 2p1·pt = 1−t13, a2 = 2p2·pt = 1−t23,
a3 = 2pt·p̄t (same as 158), with s, t14, t24 rational. The survey (`out/survey3-94.json`) has the same pattern: 115 dotted words
are populated (≥ 5.1e−8 GeV⁻²), and the 56 undotted words are ≤ 2.6e−14 GeV⁻². The (a1,a2,a3) degree equals the pt-carrying rank for all 171
words. Degree maxima: ε 6, s 18, t14 16, t24 26, rational 27, kinematic 30, joint 36.

| group | words (pt rank) | entries | union lower set | Σ per-word lower sets | adapted tensor box | Σ per-word dense, original |
|---|---|---:|---:|---:|---:|---:|
| g00 | 116 (48×0, 58×1, 10×2) | 1 042 | 100 498 | 1 776 848 | 1 108 485 | 2.1e7 |
| g01 | 39 (35×2, 4×3) | 351 | 288 962 | 3 919 674 | 3 225 600 | 5.4e7 |
| g02 | 16 (16×3) | 144 | 489 090 | 4 837 813 | 3 907 008 | 7.0e7 |
| **all** | **171** | **1 537** | **878 550 per prime** | 1.05e7 | – | 1.45e8 |

The block-wide dense tensor of the rank ≤ 2 code would be 7.4e6 points per prime with a 91 GB value array. It was not run.

**Result.** 171/171 words lifted over Q with 24 732 826 terms. The largest integer has 53 bits. Fit primes per word: 1 (9),
2 (80), 3 (76), 4 (6), each verified on one more prime; six primes were run. Two held-out primes gave 0 mismatches; the
objects total 161.8 MB gzip. Every per-entry and holdout check passed for all groups and all six primes.
Per-prime cost was 4 600–7 600 CPU-s with peak RSS 2.4–4.0 GB in the group parent. Probes took 460–925 s per prime in total.
Interpolation took 171 s when the node was quiet and up to 2 506 s under user-wide memory pressure: other workloads of the
same user held ≈ 385 GB, and the job's pages were partly swapped. Lift took 923 s and the held-out primes 378 s.

**Validation of all 171 words** (`out94/validate-all/`, same suite with the 94 factor names λ = (t14+t24−2)²−4s, G = (1−t14)(1−t24)−s,
s+t24−1 and root sqrtG3; alternate plan `plan-94-alternate`): **171/171 pass every hard check.** 48 words are h-independent
and 2 words have one structurally zero row. Validation CPU totals 9 927 s, at most 413 s for one word.

A generic-kinematics finding: three of the random rational draws landed exactly on t13 = 1 or t23 = 1, i.e. p1·pt = 0 or
p2·pt = 0. There the native pipeline itself is non-generic ("replay pivot changed"), although the objects are polynomial in
those variables and have no pole there. The validator records such points under `random_points_rejected_as_non_generic` and
draws the next point. This was added after the first failure of word [0,1,1,1,2,0,1,0,−1,−1,−1]; that attempt's logs are
kept as `*.first-attempt.*`. Words whose first draws were generic are validated exactly as before; this was checked on A.

**Physical contraction of the whole 94 block at 500 GeV** (`out94/physical-block94.json`): the kernels are identical to
those from the archived map for all 171 words and the union, in both flavours. Every word lies within the s4/s0 bounds at
500 GeV and at paper1.

| 171 rank-3 words of mask 94 (overlap, not an increment) | s4 | s0 |
|---|---:|---:|
| n_l¹ raw finite, GeV⁻² | +3.2614006795586859e−3 | +3.2614006795586859e−3 |
| n_l¹ with exp(2γ_E ε) | +2.9494172517942208e−3 | +2.9494172517942208e−3 |
| n_l⁰ raw finite | −2.1583854878029040e−1 | −2.1583854878029040e−1 |
| n_l⁰ with exp(2γ_E ε) | −1.4352377500818563e−1 | −1.4352377500818563e−1 |

|s4−s0| is 6.8e−25 (n_l¹) and 3.5e−23 (n_l⁰), inside combined bounds of 4.3e−21 and 1.6e−19. The union kernel needs no
canonical weight 5; as for 158, 24 single words have ε⁻⁵ kernel terms that cancel in the sum, and the sum of per-word values
equals the union. Sheet controls: conjugated masters change the projections by 19 % and 41 %, a flipped sqrtG3 sign by 9 %
and 16 %. The rank ≤ 2 block of 94 (124 words) plus this 171-word block give a 295-word partial overlap of n_l¹
−6.530e−3 and n_l⁰ −2.745e−2 GeV⁻² (raw). Timing: object load 36 s; chart specialisation of the union 413 s cold and 412 s warm
(pure Python); kernels 2.1 s; transport 0.04 s; 1 991 s in total including all per-word and paper1 runs.

## 9. Certified boundary for the rest (rank ≥ 4) and feasibility — `out/count-rank4plus-158.json`

Not reconstructed: the 285 words of numerator rank ≥ 4 per mask (135 rank 4, 90 rank 5, 60 rank 6). Their adapted-coordinate
degrees were **measured** on the same 11-line protocol (864 probes, 9 s, both joint lines agree;
`out/deg-rank4plus/`). The maxima are ε 8, a-total 4 (never above 4, consistent with the h survey), s 21, t13 22, t23 28,
rational 31, kinematic 33, joint 41. Exact lattice counts of the per-entry lower sets, without materialising them
(`src/count_lowersets.py`), give a single entry of up to **948 150 points** (word [0,1,1,2,2,0,0,1,0,−3,−3]).

The same count is calibrated on rank 3. There the sum over words of the largest entry, 5.11e6, is close to the true sum of
per-word lower sets, 5.24e6. For rank ≥ 4 that sum is 3.5e7 points. On the rank-3 calibration, grouping gives a union of
about 2× the largest word per group. A rank ≥ 4 block would therefore need several 10⁶ probe points per prime, roughly
1–2·10⁴ CPU-s per prime at 4.7 ms per point. With more than 39-bit integers it would need 4–6 primes, i.e. 15–30 CPU-hours.

Memory is the binding constraint. 2 565 entries × 2·10⁶ points × 8 B is about 41 GB of probe values. A low-memory
implementation would stream probe values per entry block to local disk, or re-probe per entry block. That is the next
step; it was **not started**, and no sector-wide dense grid was run. The rank-3 block itself never exceeded 1.8 GB (158).

## 10. Limitations

* **Probabilistic in the usual finite-field sense.** The evidence for exactness is: 31-bit primes and random points;
  degrees measured on lines (two independent line sets agree for A–E); holdout points in every run; per-entry
  lower-set and attainment checks; 2 held-out primes per object; exact agreement over Q at random charts with random h and
  ε and at paper1; identity with the archived exact 500 GeV map; an independent elimination order mod an unused prime; an
  independent dense reconstruction (A, B) and an independent grouped reconstruction (A–E).
* **Assumptions that were measured, not assumed:** (a1,a2,a3)-degree = ptbar rank (158) / pt-carrying rank (94); per-entry
  degrees. Lowering any bound by one is detected (§4). **Taken from the rank ≤ 2 campaign:** the certified per-entry
  denominator exponents (whole sector, 11 lines). Any error there would make the interpolated N non-polynomial, which the
  holdouts would expose.
* **Validity domain.** The objects are valid off the certified denominator surfaces (λ, G, s+t13+t23−1, … for 158) and the
  Γ-function ε poles. On those surfaces the native pipeline itself is non-generic (§4).
* **Physical scope.** Flavour-projection weights exist only at the 500 GeV event. Physical projections are given there;
  paper1 gets raw word integrals only. All physical numbers are overlaps with existing fixed-chart contributions.
  Single-word finite parts of 24 words (158) are incomplete without weight-5 T1 data; they cancel in sums (§7).
* **Costs not optimised:** per-prime setup rebuilds the lower sets (up to 6 min under load); chart specialisation is pure
  Python (146 s for the whole 158 block); held-out-prime evaluation is per-point numpy.
* **Code changed mid-campaign.** It became mask-parametric (`RANK3_MASK`, default 158). `unique_rows` replaced
  `np.unique(axis=0)` (same order). `LowerSet.interpolate` was rewritten points-major. Each change was verified to
  reproduce earlier outputs exactly (survey, A validation, A/C residues). Earlier per-prime 158 results were produced by the
  previous `lowerset.py` revision; the grouped and per-word lifts agree.

## 11. Reproduction

```
cd checks/native-campaign/rank3-five-invariant-158-tPV2f0IF
source src/env.sh                                  # PY, primes, word ids A..E
$PY src/survey3.py out/survey3-158.json            # selection evidence (3 s)
src/run_words.sh 4 "$FIT_PRIMES" $A $B $C $D $E    # per-word degrees + lower-set recon (resumable)
for W in $A $B $C $D $E; do $PY src/lift3.py $W out/res out/obj/$W.json.gz; $PY src/validate3.py out/obj/$W.json.gz out/validate/$W.json; done
$PY src/physical3.py out/physical-ABCDE.json out/obj/{$A,$B,$C,$D,$E}.json.gz
# matched dense comparison: python3 -B src/memtime.py OUT -- $PY ../five-invariant-s94-158-1ghWpD0n/src/recon.py 158 out/block/block-$B.json 2147482951 out/dense/$B --hvar --workers 8 --chunk 1500
# whole rank-3 block:
$PY src/group3.py degrees out/deg-all $(cat out/rank3-wids.txt); $PY src/group3.py plan out/deg-all out/plan-all.json $(cat out/rank3-wids.txt)
src/run_groups.sh 10 "2147482951 2147482949 2147482943 2147482937" g02 g01 g00
$PY src/lift_many.py out/res-grp out/obj-all $(cat out/rank3-wids.txt)
src/validate_many.sh 158 out/obj-all out/validate-all 6 $(cat out/rank3-wids.txt)
$PY src/physical3.py out/physical-block158.json out/obj-all/*.json.gz
# mask 94: same with RANK3_MASK=94, out94/, src/run_groups94.sh (plan out94/plan-all-v2.json)
```
Objects are read with `src/evalobj3.py`: `load(path).at_Q(eps, (s,t13,t14,t23,t24), h)`, `.restrict(x, h)`.
