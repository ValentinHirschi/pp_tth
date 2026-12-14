# Symanzik wave 5: 36 zero-overlap graphs (26 gg + 10 q qbar)

Bare single-graph full SU(3) Born interferences of **36** two-loop n_l^0 graphs (**26 gg + 10 q qbar**) of Symanzik wave 5 set 1, at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts, with **zero repository overlap at every order**. Intra-batch orientation-mirror pairs and shared eps^-1 poles are disclosed below. Produced by **GPT 6.3 Astra**, independently certified (fresh context, cross-model) by **Claude Opus 5.5**: **36/36 release_zero_overlap, 0 withhold**. Public two-loop count **2,842 -> 2,878 / 4,482 (64.2%)**; `gg-two_loop_born-0` **1,885 -> 1,911 / 3,313**; `qqbar-two_loop_born-0` **427 -> 437 / 639**; n_l^1 530 / 530 unchanged; open **1,640 -> 1,604**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Zero overlap with the repository at every order, but not within the batch: 11 closed-top-loop orientation-mirror pairs carry identical values (eps^-1..+1; D494/D496 eps^0..+1) and 8 further pairs share an eps^-1 pole; every pair keeps two distinct stable IDs (two distinct labelled graphs, proven from the generator records to differ only by the fermion-flow orientation of the closed top loop). All are disclosed in intra_batch_disclosures.
- Release-time overlap re-scan at a547f750 (the base of this release; it includes benchmarks/frontF-wave4-12graphs-m196db-m7eb6): one linear pass over 6,359 tracked files (4668 plain, 1682 gz, 9 xz; 2,638,321,640 bytes decoded, 0 read errors), tuple keys (decimal exponent, 11-digit prefix), Re and Im separately, every chart and order eps^-8..+1, all 59 graphs of the release at once; synthetic (plain, gzip, xz, bzip2, x10 mantissa) and real-container (plain, gzip, xz) positive controls fired. This package: 0 token matches at 12 or more digits (0 at 16 or more), all at pole orders and all inside the normalised allow-list; 0 eps^0 / eps^+1 matches; 0 numerical-zero-order matches; 0 undocumented matches.
- Within-u_abs agreements between graphs of this package: 22 pairs; 19 are disclosed intra-batch pairs; the others are chance agreements of individual entries, listed in within_u_abs_coincidences (not shared values).
- Precision: worst eps^0 u_rel (max over the four charts) is 2.1309e-04 (D5627); every graph is at or below the 1e-3 release cut. Outward u_abs: all 1,440 chart x order entries carry the certified three-significant-digit outward u_abs and zero flags (value parity with the producer: 0 differences; 0 shortfalls; 0 zero-floor violations).
- Certifier strings carried with worker tags or internal role codes removed (meaning unchanged): 7 strings reworded; the certified allow-list block is carried with that rewording only, and its SHA-256 is pinned in verify.py.
- Dashboard not updated by this commit (by design): 36 pending moves for the dashboard steward after the moves of frontF-wave3-mc49b-4graphs, frontF-wave4-12graphs-m196db-m7eb6, frontF-m1f895-d3402-d3408-2graphs, frontJE-qqbar-md5b-d403-d417-eps0-2graphs, frontF-part3-m9eb-4graphs; public two-loop 2,842 -> 2,878 / 4,482 (64.2%), open 1,640 -> 1,604.

Independent cross-model certification, Claude Opus 5.5, failed_or_unmet_first restated for the public record:

- Intra-batch finite collisions exist (not counted as overlap): 17 pairs (34 graphs, all inside this release) carry bit-identical values at eps^-1..+1 (D494/D496 at eps^0..+1). Each pair is proven from the tracked generator records to be two distinct labelled graphs that differ only by the fermion-flow orientation of the closed top loop (same vertices, external legs, weight; every other edge identical). Following the Wave-4 identical-orientation precedent they keep distinct stable IDs; the release must disclose them (intra_batch_pairs).
- Set 2 tag: the 8 Set-2 graphs share only eps^-2 with the repository, but each also shares eps^-1 (and eps^-2) with its intra-batch Set-2 partner (D1270/D1272, D1285/D1286, D359/D361, D374/D375; 38-40 digits; eps^0 differs by 1.7e-7..5.0e-7 >> u). They are therefore tagged eps_m1_shared_pole_verified_distinct, not eps_m2_only (repo_tag eps_m2_only is kept per graph).
- eps^0 u_rel closest to the 1e-3 cut: D1829 0.00085739 (raw|mu2=1), D0733 0.000403743, D196 0.00022533; all <= 1e-3.
- The hkc 6-digit u_abs_hkc under-covers the exact declared uncertainty formula in 991 of 2520 entries (7th-digit rounding); the published 3-significant-digit u_abs covers it in every entry (0 shortfalls). The release must take u_abs and zero flags for all eps^-8..+1 from u_abs_outward_3sig_eps_m8_p1 (identical to the producer u_abs, 0 raised, 0 zero-flag changes).
- Concurrent production runs hold values for 47 of the 63 graphs (Front F part 3 v2: 12 M4b7a9e1755; Front JE wave 3: 25; Front A compact: 10). Parity with the producer holds for every entry (0 fails), but none of them may be published in addition: the release publishes each stable ID once, from this manifest.
- Bank sources from two workspace roots without a milestone file (two local compact-bank runs) are consumed (15 keys); they are SHA-pinned, (U,F)-verified, A/B-route-checked and binary64-screened here. 0 superseded-run sources.

Producer (GPT 6.3 Astra), failed_or_unmet_first restated for the public record:

- Fewer than 100 precision-qualified graphs, and fewer than 30 precision-qualified q qbar graphs, in the wave-5 harvest (producer targets).
- Finite-order relative uncertainty above 1e-3 on at least one chart: D5628 and D5644 are held by the producer and are not part of this release.
- Non-allowlisted component matches needed review for 19 graphs; the independent certification resolved all 19 to release_shared_pole_allowlist (7 here, 12 M4b7a9e1755 graphs certified separately and not part of this release).

## Credits and authorization

- Producer: **GPT 6.3 Astra** (Symanzik wave 5 global harvest: RustRed reductions, exact Symanzik (U, F) master reuse from RustFlow banks, hkc contraction)
- Independent cross-model certification: **Claude Opus 5.5** (independent fresh-context cross-model certification at fc30cbbc: 36/36 release_zero_overlap, 0 withhold)
- Release packaging and the release-time audits (certified outward u_abs over eps^-8..+1, value parity with the producer, chart transport, repository-wide overlap re-scan at a547f750 with cross-package checks over the five packages of this release, self-contained verifier and negative controls): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model certification of Claude Opus 5.5 (36/36 release_zero_overlap, 0 withhold), with the certified allow-list and all 9 required standing labels carried verbatim (worker tags removed), re-scanned at a547f750 by the release steward.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only (4 charts exp|raw x mu=mt|mu2=1, eps^-8..+1). No channel totals or counterterms.
2. One numerator exporter. Stored RustRed fresh primes 900 and 901 re-verified twice (Python big-int re-evaluation of ff.json and the pinned hkc_v2 probe), 742,764 residues, 0 mismatches; they share the reduction checkpoint. No independent IBP reduction.
3. Single RustFlow engine family. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik (U,F) identities (2170 bank masters, 226 keys incl. 61 new Wave-5 keys, 0 failures); 11 one-loop-product keys match closed forms.
4. Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, from u_abs_outward_3sig_eps_m8_p1 in this manifest. Master reads are restricted to -4 through +3. Digits beyond u_abs are informational.
5. Keep distinct stable IDs for the 17 intra-batch closed-top-loop orientation-mirror pairs (identical values) and disclose every intra-batch shared-pole pair listed in intra_batch_pairs. Only the listed pole partners (eps^-2, eps^-1) are allowed, never eps^0 or eps^+1.
6. Shared-pole graphs: every eps^-1/eps^-2 partner is a different graph (distinct stable ID, structural discriminator, and our finite parts appear nowhere at fc30cbbc). Shared poles are expected from common sub-divergence / IR structure.
7. D196 and D331 (Md553a7978f, qqbar leading-Nc^2): Md553a7978f <=6-line qqbar leading-Nc^2 graph: with D355, D371 (released) and D184, D333 (Wave 4 released) this closes 6/6 Md553a7978f <=6-line and moves qqbar leading-Nc^2 from 194 to 196 / 214 (91.6%) once the release publishes it.
8. Empirical uncertainties. Values (re, im) are the GPT 6.3 Astra producer values pinned in input_sha256; the independent 210-digit re-contraction agrees to >= 184.6 digits of scale and the pinned hkc_v2 rerun reproduces them bit for bit.
9. Excluded here and certified elsewhere: the 12 Front F graphs M196db5ca9a (8) + M7eb61ca3e7 (4) were certified separately and are published in benchmarks/frontF-wave4-12graphs-m196db-m7eb6; they are not part of this release.

## Allow-list (binding)

Binding: no repository match of this package's values is tolerated at any order (no allow-list).

No allow-listed partner.

No release-time additions were needed for this package.

## Intra-batch disclosures

| pair | kind | orders | stable IDs |
|---|---|---|---|
| D0769/D0771 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `faa2d2ae5d1a9cd5427200f343d638f0` / `979fc3172a3eee75167cdb2be17fb598` |
| D1450/D1461 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `d5ff7d6bf382d658b6eb1161604ee887` / `35ed448b69a5b5ac86c30d3670deca1f` |
| D1472/D1477 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `38871e9fdbaba95e18aa681c67aa4045` / `c5a3c8700395bdeea1b0e358c20e5f39` |
| D1776/D1778 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `251158cfaa429a7ce2bb731de74015f7` / `8101f6c23d7f3718d1d974efc9c202fb` |
| D2755/D2767 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `4fbe47108ea6183a85de3ff66a27fa73` / `f6c5986345c74feaa1ab4bd579150b73` |
| D2760/D2774 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `a5597b94f47af7843eef280ad102c8b9` / `0e5ab8d7b79cddece1ec69c55ed19549` |
| D2763/D2771 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `f62b55a67481fdf0082824de79ed3c61` / `ac33a5e446e4e10077d5729568fcc359` |
| D494/D496 | orientation_mirror_identical_value | eps^0, eps^1 | `45fb12ee237689a0aa79a4683fc2a4a5` / `e1124899cadea748c110f45bcf7fe585` |
| D679/D691 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `e7997b1d7db95b0003daa015df1f3c49` / `f86e2bf3abca4fc036e108eddbe96949` |
| D684/D698 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `9971cce65ba74102b92e4732c5735237` / `9302355d9a510b0ae44a36cc6e42c1a7` |
| D687/D695 | orientation_mirror_identical_value | eps^-1, eps^0, eps^1 | `a159bb95da48d126d433c4a72d9610af` / `97d15b231baf3036c7ab95febec6cd9f` |
| D2755/D2760 | intra_batch_shared_pole_verified_distinct | eps^-1 | `4fbe47108ea6183a85de3ff66a27fa73` / `a5597b94f47af7843eef280ad102c8b9` |
| D2755/D2774 | intra_batch_shared_pole_verified_distinct | eps^-1 | `4fbe47108ea6183a85de3ff66a27fa73` / `0e5ab8d7b79cddece1ec69c55ed19549` |
| D2760/D2767 | intra_batch_shared_pole_verified_distinct | eps^-1 | `a5597b94f47af7843eef280ad102c8b9` / `f6c5986345c74feaa1ab4bd579150b73` |
| D2767/D2774 | intra_batch_shared_pole_verified_distinct | eps^-1 | `f6c5986345c74feaa1ab4bd579150b73` / `0e5ab8d7b79cddece1ec69c55ed19549` |
| D679/D684 | intra_batch_shared_pole_verified_distinct | eps^-1 | `e7997b1d7db95b0003daa015df1f3c49` / `9971cce65ba74102b92e4732c5735237` |
| D679/D698 | intra_batch_shared_pole_verified_distinct | eps^-1 | `e7997b1d7db95b0003daa015df1f3c49` / `9302355d9a510b0ae44a36cc6e42c1a7` |
| D684/D691 | intra_batch_shared_pole_verified_distinct | eps^-1 | `9971cce65ba74102b92e4732c5735237` / `f86e2bf3abca4fc036e108eddbe96949` |
| D691/D698 | intra_batch_shared_pole_verified_distinct | eps^-1 | `f86e2bf3abca4fc036e108eddbe96949` / `9302355d9a510b0ae44a36cc6e42c1a7` |

- **D2796/D5643**, eps^+1 im, raw|mu=mt: -7.924561e-08 vs -7.988114e-08 (u_abs 1.66e-12 and 8.97e-10; relative difference 7.956e-03). Chance agreement of individual entries within the combined u_abs; not a shared value (the pair is separated beyond u_abs elsewhere).
- **D5389/D5627**, eps^+1 im, exp|mu=mt: -2.356659e-08 vs -2.356783e-08 (u_abs 1.05e-14 and 2.32e-10; relative difference 5.267e-05). Chance agreement of individual entries within the combined u_abs; not a shared value (the pair is separated beyond u_abs elsewhere).
- **D5405/D5643**, eps^+1 im, exp|mu=mt: -8.248307e-08 vs -8.248741e-08 (u_abs 3.66e-14 and 8.11e-10; relative difference 5.267e-05). Chance agreement of individual entries within the combined u_abs; not a shared value (the pair is separated beyond u_abs elsewhere).

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the producer, about 185 significant digits), `u_abs`, `u_abs_diagnostic_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs and zero flags

u_abs is the certified three-significant-digit outward bound (u_abs_outward_3sig_eps_m8_p1 of the certification), equal entry by entry to the producer's published u_abs and never below the producer's 6-digit diagnostic print (u_abs_diagnostic_6sf); numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. Digits beyond u_abs are informational. The release audit confirms value parity of every u_abs with the producer, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 1,440 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Graphs

| graph | cell | family | chart | disposition | leading order | worst rel. u at eps^0 | repository matches (orders) |
|---|---|---|---|---|---|---|---|
| D0769 | gg-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^-1 | 3.91e-07 | 0 |
| D0771 | gg-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^-1 | 3.91e-07 | 0 |
| D1450 | gg-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^-1 | 4.13e-07 | 0 |
| D1461 | gg-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^-1 | 4.13e-07 | 0 |
| D1472 | gg-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^-1 | 3.90e-07 | 0 |
| D1477 | gg-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^-1 | 3.90e-07 | 0 |
| D1776 | gg-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^-1 | 7.38e-07 | 0 |
| D1778 | gg-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^-1 | 7.38e-07 | 0 |
| D2755 | gg-two_loop_born-0 | M88403c7bc0 | FamId | release_zero_overlap | eps^-1 | 3.36e-05 | 0 |
| D2760 | gg-two_loop_born-0 | M4d183e662a | FamId | release_zero_overlap | eps^-1 | 3.95e-06 | 0 |
| D2761 | gg-two_loop_born-0 | M4d183e662a | FamId | release_zero_overlap | eps^-2 | 1.03e-05 | 0 |
| D2763 | gg-two_loop_born-0 | M1419379e1b | FamId | release_zero_overlap | eps^-1 | 3.09e-07 | 0 |
| D2767 | gg-two_loop_born-0 | M88403c7bc0 | FamId | release_zero_overlap | eps^-1 | 3.36e-05 | 0 |
| D2771 | gg-two_loop_born-0 | M1419379e1b | FamId | release_zero_overlap | eps^-1 | 3.09e-07 | 0 |
| D2774 | gg-two_loop_born-0 | M4d183e662a | FamId | release_zero_overlap | eps^-1 | 3.95e-06 | 0 |
| D2796 | gg-two_loop_born-0 | M4d183e662a | FamHeavy | release_zero_overlap | eps^-2 | 1.63e-05 | 0 |
| D494 | qqbar-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^0 | 1.85e-05 | 0 |
| D496 | qqbar-two_loop_born-0 | M9ffb3040ab | FamId | release_zero_overlap | eps^0 | 1.85e-05 | 0 |
| D5327 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | release_zero_overlap | eps^-3 | 3.83e-07 | 0 |
| D5335 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | release_zero_overlap | eps^-3 | 3.84e-07 | 0 |
| D5389 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | release_zero_overlap | eps^-2 | 1.17e-06 | 0 |
| D5405 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | release_zero_overlap | eps^-2 | 1.17e-06 | 0 |
| D5445 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | release_zero_overlap | eps^-3 | 3.60e-07 | 0 |
| D5453 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | release_zero_overlap | eps^-3 | 3.60e-07 | 0 |
| D5508 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | release_zero_overlap | eps^-2 | 8.48e-06 | 0 |
| D5524 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | release_zero_overlap | eps^-2 | 8.49e-06 | 0 |
| D5627 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | release_zero_overlap | eps^-2 | 2.13e-04 | 0 |
| D5643 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | release_zero_overlap | eps^-2 | 2.13e-04 | 0 |
| D679 | qqbar-two_loop_born-0 | M88403c7bc0 | FamId | release_zero_overlap | eps^-1 | 2.09e-04 | 0 |
| D684 | qqbar-two_loop_born-0 | M4d183e662a | FamId | release_zero_overlap | eps^-1 | 1.49e-05 | 0 |
| D685 | qqbar-two_loop_born-0 | M4d183e662a | FamId | release_zero_overlap | eps^-2 | 1.48e-05 | 0 |
| D687 | qqbar-two_loop_born-0 | M1419379e1b | FamId | release_zero_overlap | eps^-1 | 2.15e-06 | 0 |
| D691 | qqbar-two_loop_born-0 | M88403c7bc0 | FamId | release_zero_overlap | eps^-1 | 2.09e-04 | 0 |
| D695 | qqbar-two_loop_born-0 | M1419379e1b | FamId | release_zero_overlap | eps^-1 | 2.15e-06 | 0 |
| D698 | qqbar-two_loop_born-0 | M4d183e662a | FamId | release_zero_overlap | eps^-1 | 1.49e-05 | 0 |
| D720 | qqbar-two_loop_born-0 | M4d183e662a | FamHeavy | release_zero_overlap | eps^-2 | 7.25e-06 | 0 |

## Repository-wide overlap scan

Release-time overlap re-scan at a547f750 (the base of this release; it includes benchmarks/frontF-wave4-12graphs-m196db-m7eb6): one linear pass over 6,359 tracked files (4668 plain, 1682 gz, 9 xz; 2,638,321,640 bytes decoded, 0 read errors), tuple keys (decimal exponent, 11-digit prefix), Re and Im separately, every chart and order eps^-8..+1, all 59 graphs of the release at once; synthetic (plain, gzip, xz, bzip2, x10 mantissa) and real-container (plain, gzip, xz) positive controls fired. This package: 0 token matches at 12 or more digits (0 at 16 or more), all at pole orders and all inside the normalised allow-list; 0 eps^0 / eps^+1 matches; 0 numerical-zero-order matches; 0 undocumented matches.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/frontF-wave3-mc49b-4graphs`, `benchmarks/frontF-wave4-12graphs-m196db-m7eb6`, `benchmarks/frontF-m1f895-d3402-d3408-2graphs`, `benchmarks/frontJE-qqbar-md5b-d403-d417-eps0-2graphs`, `benchmarks/frontF-part3-m9eb-4graphs`; not by this commit: **36 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,842 -> 2,878 / 4,482 (64.2%)**; open **1,640 -> 1,604**
- `gg-two_loop_born-0` **1,885 -> 1,911 / 3,313**; `qqbar-two_loop_born-0` **427 -> 437 / 639**
- n_l^1 530 / 530: unchanged
- families: gg-two_loop_born-0/M1419379e1b: 2 -> 4 / 24 public; gg-two_loop_born-0/M4d183e662a: 2 -> 6 / 24 public; gg-two_loop_born-0/M88403c7bc0: 0 -> 2 / 12 public; gg-two_loop_born-0/M9ffb3040ab: 7 -> 15 / 67 public; gg-two_loop_born-0/Mdb2f06aa16: 48 -> 58 / 102 public; qqbar-two_loop_born-0/M1419379e1b: 2 -> 4 / 8 public; qqbar-two_loop_born-0/M4d183e662a: 2 -> 6 / 8 public; qqbar-two_loop_born-0/M88403c7bc0: 0 -> 2 / 4 public; qqbar-two_loop_born-0/M9ffb3040ab: 1 -> 3 / 27 public
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/M1419379e1b | 24 | 2 | 2 | 4 | 20 |
| gg-two_loop_born-0/M4d183e662a | 24 | 2 | 4 | 6 | 18 |
| gg-two_loop_born-0/M88403c7bc0 | 12 | 0 | 2 | 2 | 10 |
| gg-two_loop_born-0/M9ffb3040ab | 67 | 7 | 8 | 15 | 52 |
| gg-two_loop_born-0/Mdb2f06aa16 | 102 | 48 | 10 | 58 | 44 |
| qqbar-two_loop_born-0/M1419379e1b | 8 | 2 | 2 | 4 | 4 |
| qqbar-two_loop_born-0/M4d183e662a | 8 | 2 | 4 | 6 | 2 |
| qqbar-two_loop_born-0/M88403c7bc0 | 4 | 0 | 2 | 2 | 2 |
| qqbar-two_loop_born-0/M9ffb3040ab | 27 | 1 | 2 | 3 | 24 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 9 standing labels (results, manifest and README), the certified allow-list (verbatim) and its normalised guard form, the release-time additions, the intra-batch disclosures, value digests and format, the certified outward u_abs and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), 12-digit intra-batch collisions, a repository guard over other benchmark value tables and the allow-listed partner files (any 12-digit agreement fails unless it is listed for that graph, order, part and file), and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` runs them all.
