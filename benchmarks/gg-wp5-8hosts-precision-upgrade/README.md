# gg WP5 box-bubble hosts: precision upgrade of 24 already-public graphs (archived 500 GeV only)

Two-loop g g -> t tbar H graphs of the WP5 box-bubble class: a massless one-loop self-energy (light-quark, ghost or gluon loop) inserted into a one-loop box host. Eight hosts, **D0159, D0156, D0499, D0494, D0490, D0464, D0487, D0157**, each with its three bubble flavours: **24 graphs, all `release-with-label`, 0 withheld**.

- **8 gg n_l^1 hosts** (light-quark loop, `gg-two_loop_born-1`) and **16 gg n_l^0 partners** (ghost and gluon loops, `gg-two_loop_born-0`).
- **All 24 are precision upgrades of already-public graphs: 0 new graphs.** Every graph is already `complete` at the base commit `4aa2572e0ff283c685bd05ed2937f8ef328cfb35` and already shipped in one of four public packages (`gg-wp5-box-batch1-two-ggg`, `gg-wp5-box-batch2`, `gg-wp5-box-batch1-one-ggg`, `gg-wp5-third-order-9hosts`). The public graph count stays **2,188/4,482**. Nothing in `dashboard/` is changed by this package.
- The new values **supersede the archived-event values** of those packages with max U/M <= 1e-8 (one labelled miss, D0263 at 1.27e-8), down from public U/M 2.7e-07 .. 0.00053. The 1 TeV (authors1tev) values of the older packages are not recomputed and stay as they are.
- G5 against the prior public values: on every non-structural-zero entry, **every Re/Im component is within 3 u_old** of the prior public value (u_old = that package's own u_abs): 0 shifts > 3 u_old on all 24 graphs, worst |d|/u_old = 1.7.

Every graph is keyed by **(stable_id, cell)**. `stable_id` is the dashboard graph_id. Display names such as D0156 are not unique across cells. Match by stable id and cell, never by name.

Event: `archived` = sqrt(s) = 500 GeV, m_t = 173.3 GeV. The package covers the **archived only** event.

## Graphs

| display name [cell] | stable_id | host | loop | prior public package | public max U/M | pre-registered-settings max U/M | shipped max U/M | G5: components within 3 u_old, worst \|d\|/u_old | review max \|rev-prod\|/M | extra labels |
|---|---|---|---|---|---|---|---|---|---|---|
| D0159 [gg-two_loop_born-1] | `83887e34207aa68d7196ca7b8bb2b592` | D0159 | light-quark loop | `gg-wp5-box-batch1-two-ggg` | 0.00019 | 8.8e-09 | 8.8e-09 | 96/96, 0.024 | 7e-11 | - |
| D0263 [gg-two_loop_born-0] | `53bc0c98d14c98232774ab6886f57c60` | D0159 | ghost loop | `gg-wp5-box-batch1-two-ggg` | 0.00053 | 1.3e-08 | 1.3e-08 | 96/96, 0.025 | 9.9e-11 | U/M target miss |
| D0545 [gg-two_loop_born-0] | `e305b40fd60990bdc9d5e69680905a26` | D0159 | gluon loop | `gg-wp5-box-batch1-two-ggg` | 0.00023 | 9.1e-09 | 9.1e-09 | 96/96, 0.025 | 7.2e-11 | - |
| D0156 [gg-two_loop_born-1] | `9e6e434858c95c8337c889f35605e620` | D0156 | light-quark loop | `gg-wp5-box-batch2` | 1.8e-05 | 1.6e-09 | 1.6e-09 | 88/88, 0.17 | 1.2e-13 | structural zero |
| D0265 [gg-two_loop_born-0] | `e1d9edf7403ead41428295a9f8144ef6` | D0156 | ghost loop | `gg-wp5-box-batch2` | 4e-05 | 1.8e-09 | 1.8e-09 | 88/88, 0.16 | 1.3e-13 | structural zero |
| D0547 [gg-two_loop_born-0] | `7f6502b647e2441de5cefbfde54d31d6` | D0156 | gluon loop | `gg-wp5-box-batch2` | 2.2e-05 | 1.7e-09 | 1.7e-09 | 88/88, 0.17 | 1.2e-13 | structural zero |
| D0499 [gg-two_loop_born-1] | `b756ebbabf81e476c05a515f362469af` | D0499 | light-quark loop | `gg-wp5-box-batch2` | 4.9e-05 | 1.4e-09 | 1.4e-09 | 88/88, 0.22 | 6.6e-13 | - |
| D0382 [gg-two_loop_born-0] | `ae3f3eb897500ec2c21033a7aac116b3` | D0499 | ghost loop | `gg-wp5-box-batch2` | 0.0001 | 1.5e-09 | 1.5e-09 | 88/88, 1.4 | 7.1e-13 | - |
| D0880 [gg-two_loop_born-0] | `a1702fe442506b1a3e8e9925ecc535cf` | D0499 | gluon loop | `gg-wp5-box-batch2` | 6e-05 | 1.5e-09 | 1.5e-09 | 88/88, 0.26 | 6.9e-13 | - |
| D0494 [gg-two_loop_born-1] | `eea3f44139ef6b4e6347d47113d9e327` | D0494 | light-quark loop | `gg-wp5-box-batch1-one-ggg` | 8.4e-05 | 1.8e-09 | 1.8e-09 | 88/88, 0.8 | 7.1e-14 | - |
| D0374 [gg-two_loop_born-0] | `16ba8e151feebd1a6a2faefe067de62b` | D0494 | ghost loop | `gg-wp5-box-batch1-one-ggg` | 0.0002 | 2.1e-09 | 2.1e-09 | 88/88, 1.7 | 7.8e-14 | - |
| D0866 [gg-two_loop_born-0] | `d57dafb0b74c221228c726732b6f0647` | D0494 | gluon loop | `gg-wp5-box-batch1-one-ggg` | 0.0001 | 1.8e-09 | 1.8e-09 | 88/88, 0.75 | 7.3e-14 | - |
| D0490 [gg-two_loop_born-1] | `3f562449a7821cc2e08780743e13a113` | D0490 | light-quark loop | `gg-wp5-third-order-9hosts` | 7.7e-05 | 2.1e-08 | 1.9e-10 | 88/88, 0.42 | 3.1e-13 | post-hoc refinement |
| D0380 [gg-two_loop_born-0] | `c1643052a238d970394d016c5b0bf70d` | D0490 | ghost loop | `gg-wp5-third-order-9hosts` | 0.00025 | 3.6e-08 | 3.1e-10 | 88/88, 0.4 | 5.5e-13 | post-hoc refinement |
| D0872 [gg-two_loop_born-0] | `8a7b6f1c42c31976d788cfa7ecfafc3b` | D0490 | gluon loop | `gg-wp5-third-order-9hosts` | 9.3e-05 | 2.2e-08 | 1.9e-10 | 88/88, 0.41 | 3.3e-13 | post-hoc refinement |
| D0464 [gg-two_loop_born-1] | `e191a7a934c4b0da78dca4867568a84b` | D0464 | light-quark loop | `gg-wp5-box-batch1-one-ggg` | 1.4e-05 | 5.9e-10 | 5.9e-10 | 88/88, 0.0056 | 7.9e-13 | - |
| D0344 [gg-two_loop_born-0] | `e9448300735b5f5a3440865db506a2ff` | D0464 | ghost loop | `gg-wp5-box-batch1-one-ggg` | 1.6e-05 | 6.4e-10 | 6.4e-10 | 88/88, 0.01 | 8.6e-13 | - |
| D0821 [gg-two_loop_born-0] | `755315b9d56aaa72f199b80d3bb3d7d3` | D0464 | gluon loop | `gg-wp5-box-batch1-one-ggg` | 1.6e-05 | 6.2e-10 | 6.2e-10 | 88/88, 0.0054 | 8.3e-13 | - |
| D0157 [gg-two_loop_born-1] | `e7857598a5341b91ac7522d93bd344f2` | D0157 | light-quark loop | `gg-wp5-third-order-9hosts` | 2.7e-07 | 1.3e-07 | 8.4e-10 | 88/88, 0.35 | 1.4e-12 | post-hoc refinement |
| D0268 [gg-two_loop_born-0] | `e372c061a48b8d5f79d044ec0e744a98` | D0157 | ghost loop | `gg-wp5-third-order-9hosts` | 3.5e-07 | 1.5e-07 | 1e-09 | 88/88, 0.35 | 1.5e-12 | post-hoc refinement |
| D0550 [gg-two_loop_born-0] | `5dff63653d4c04953995d24a6d3c24da` | D0157 | gluon loop | `gg-wp5-third-order-9hosts` | 3e-07 | 1.3e-07 | 8.9e-10 | 88/88, 0.32 | 1.4e-12 | post-hoc refinement |
| D0487 [gg-two_loop_born-1] | `34e8873f98b19330990c3b3902596fd9` | D0487 | light-quark loop | `gg-wp5-third-order-9hosts` | 1.4e-05 | 1e-09 | 5.1e-10 | 88/88, 0.1 | 3.6e-14 | re-run, x9e7 overlap |
| D0377 [gg-two_loop_born-0] | `810a4c52e87308e67cc2a0c7727c5a4b` | D0487 | ghost loop | `gg-wp5-third-order-9hosts` | 3.8e-05 | 1.7e-09 | 8.7e-10 | 88/88, 0.12 | 5.4e-14 | re-run, x9e7 overlap |
| D0869 [gg-two_loop_born-0] | `c62db446534873e457f38a5d9a6f8401` | D0487 | gluon loop | `gg-wp5-third-order-9hosts` | 1.6e-05 | 1e-09 | 5.2e-10 | 88/88, 0.11 | 3.6e-14 | re-run, x9e7 overlap |

## Values (`results.json`)

`results.json` is self-contained. For each graph, `charts` holds:

- 4 charts: `archived|mu2=1|exp`, `archived|mu2=1|raw`, `archived|mu=mt|exp`, `archived|mu=mt|raw`;
- 3 parts: `graph`, `metric`, `longitudinal` (graph = metric + longitudinal);
- `value`: eps^-4..eps^0 coefficients as [Re, Im], the producer's central values, numbers unchanged;
- `u_abs`: the shipped conservative uncertainty per order, delta1 (3 sigma linear propagation of route 1) + |R1 - R2| (two master routes);
- `U_abs` = max u_abs over the orders, `U_over_M` = U_abs / M, and per graph `M` (max |graph coefficient| over the mu2=1 charts) and `max_U_over_M`;
- `review_value`: the same coefficient from the independent review's own assembly (own reduction, own masters, own assembly).

That is 24 graphs x 4 charts x 3 parts x 5 orders = 1,440 entries. Charts: exp = exp(2 gamma_E eps) x raw; mu=mt = (m_t^2)^(2 eps) x the mu2=1 chart, with m_t = 173.3. Structural zeros: eps^-4 (all parts) for every graph, and longitudinal eps^-3 for every host except D0159 (its longitudinal eps^-3 is a genuine non-zero, about 3e-6 M, and is compared like every other entry).

Method (producer): exact one-loop IBP reduction (Laporta over finite fields in D = 4 - 2 eps and 6 - 2 eps with a dressed line of power (1+eps) / (2+eps), rational reconstruction, extra-prime check) onto unit-power D = 6 - 2 eps masters; route-1 masters by sector decomposition with contour deformation (central values), and an independent route 2 for the uncertainty. Ghost and gluon partners use the same masters times exact r_X(eps).

## Disclosures (release-with-label)

Each graph carries its labels in `results.json` (field `labels`, sha256-pinned by `verify.py`; `review_labels_verbatim` holds the independent review's own label text). By rule:

- **Numerator source (all 24 graphs).** The exported numerators (public commit 6912e854) are the same inputs as the already-public values. They were verified against the published packages (G5) and by the review's numerator-perturbation control (NC4), **not re-derived from the Clifford algebra** by the review. Everything downstream (exact IBP reduction, numerator-to-integral maps, every master, the assembly) was re-verified independently.
- **Post-hoc uncertainty refinement (D0490 family: D0490, D0380, D0872; D0157 family: D0157, D0268, D0550).** U/M <= 1e-8 was reached only after the producer's post-hoc (192, 256) route-1 refinement; at the pre-registered settings the families had U/M 2.1e-08 .. 3.6e-08 (D0490) and 1.3e-07 .. 1.5e-07 (D0157). Central values are unchanged by the refinement, and the review's pure-Rust evaluator reproduces them to <= 1.0e-10 of graph scale (D0490 family <= 5.5e-13, D0157 family <= 1.5e-12 x M).
- **D0487 re-run (D0487, D0377, D0869).** Route 2 was re-run with the pre-registered settings and route 1 refined at (192, 256), so that every D0487 master is computed in this lane (max U/M 1e-09 .. 1.7e-09 -> 5.1e-10 .. 8.7e-10). Central values unchanged.
- **D0487 overlap with `gg-wp5-x9e7ebc6e72-3hosts`.** The D0487 host is the regression anchor of that package, which does not release it. The anchor values of that lane (pinned by the package's own producer-record sha256) are shipped in `summary.d0487_overlap`. These central values agree with them to max |d|/M = 5.6e-16 over 180/180 entries (138/180 bit-identical; the others differ at double-precision round-off, far below the 1e-13 M bound). No other graph of this package appears in that package.
- **U/M target miss (D0263, ghost partner of D0159).** U/M = 1.27e-8, slightly above the 1e-8 target. The D0159 host was not refined. The review's verbatim label for D0263 also carries its generic refinement sentence; for D0263 the pre-registered and shipped U/M are the same (1.27e-8).
- **Structural zero (D0156, D0265, D0547).** Longitudinal eps^-3 is a structural zero that appears at floating-point round-off: |v| = 2.3e-20 GeV^-2 for D0156 (~1e-16 relative to graph scale), the same in every chart. The review's G5' comparison flags it in the mu2=1 exp and raw charts (2 components per graph, 6 of 1,440 entries). Treat it as 0.

## Second one-loop route (Owner Board #256)

`ninjars`, `oneloopmaster` and `TIRust` do not cover non-integer (1+eps) dressed propagator powers (D = 6 - 2 eps masters through eps^2). The independent review therefore used its own pure-Rust Feynman-parameter evaluator as the second route: **59/59** masters within 2.0e-10 of route 1 (max 1.99e-10), and **1,440/1,440** assembled entries within 1.0e-10 of graph scale (max |rev-prod|/M = 9.9e-11).

## Catani pole context (gg n_l^1, not a claim of this package)

Substituting these 8 upgraded gg n_l^1 hosts into the 441/443 gg n_l^1 graph sum (D0937 and D0939 still open, never imputed) reduces the eps^-2 residual against the Catani/Becher-Neubert prediction, in units of the gate 1.1e-13 GeV^-2 (Re / Im):

| scale | before | after (all 8 hosts) | D0159 alone |
|---|---|---|---|
| mu^2 = 1 GeV^2 | 0.883 / 1.83 | 0.0077 / 0.0185 | 0.359 / 0.296 |
| mu = m_t | 0.898 / 1.78 | 0.0077 / 0.0189 | 0.335 / 0.35 |

- **All 8 upgraded hosts are needed**: D0159 alone, the dominant shift, still leaves 0.296 .. 0.359 x gate.
- The residual is observed below the gate but **not certified by the propagated uncertainty**: u_abs_441 at eps^-2 stays dominated by WP4 D0470 (1.84e+05 x gate at mu^2 = 1, 6.43e+03 x gate at mu = m_t; D0470 has no numerator export and was not upgraded).
- The independent review's Check 2 is **PARTIAL-CONFIRM**: it reproduces the after-upgrade residuals and the blind D0937 + D0939 eps^-1 prediction, but takes the 'before' 441-graph sum and the pole prediction from the producer's 443-graph assembly. A full from-scratch 443-graph Catani verification awaits D0937 = D0939.

## Independent review

A fresh-context independent review by **Claude Opus 5.5**, separate from the producer, used no producer code, binaries or outputs. Verdict **PARTIAL-CONFIRM**: Check 1 (these 24 graphs) confirms fully: exact IBP reduction and own mod-p Laporta (0 mismatches), numerator-to-integral maps, own masters, own assembly, 24/24 graphs `release-with-label`, 1,440/1,440 entries. Check 2 (the Catani context above) is partial. All review negative controls fail loudly (sign flip in the 441 sum, dressed exponent 1+2eps, mu^2 -> 2 mu^2 without counterterm update, numerator coefficient x (1 + 1e-4)).

## Verify

```
python3 -B verify.py
```

Standard library only, no network; it writes nothing. It checks the manifest and the pinned inputs; the exact 24-graph inventory (8 gg n_l^1 + 16 gg n_l^0, no duplicates, all precision upgrades, 0 new, 0 withheld, public count unchanged); the per-graph value digests; the structure (1,440 finite entries); graph = metric + longitudinal and the structural zeros; exact raw <-> exp and mu2=1 <-> mu=mt chart transport; the ghost/gluon partner relations; G5 against the prior public packages (when present in the checkout; each pinned by its MANIFEST): |d| <= 3 u_old on every non-structural-zero component; the producer-review agreement recomputed from the shipped review values (<= 1.0e-10 M); the U/M rules; the disclosure labels; the D0487 overlap with `gg-wp5-x9e7ebc6e72-3hosts`; the Catani context numbers (no overclaim); the review summary; a privacy scan by sha256 digests; and this README.

It then runs negative controls in memory, among them a corrupted entry, a wrong mu = m_t convention transform ((m_t)^(2 eps) instead of (m_t^2)^(2 eps)), a wrong exp transform, a shift > 3 u_old, a review disagreement, dropped labels, an overclaimed Catani statement and private-text canaries. Each must make exactly its stated checks fail. Exit status 0 means PASS.

## Inputs (pinned by sha256)

- producer record: file f16ff519c9556133450bc295ae601de55c767e162becfde25df394d22e00be29, canonical content 3af138c921a51bb278bf21c45db2bc2adce02b250071732dbe567bfa4fa80996
- independent review: file 692faf81088129cfb178c94c82f2a58869f5f67500066ab7abf9426c04b29421, canonical content dd98bf6b195ab564d8ef40f01df77b8751661de9376feb6cd17510623c21290f
- prior public packages at `4aa2572e0ff283c685bd05ed2937f8ef328cfb35`: `benchmarks/gg-wp5-box-batch1-two-ggg` MANIFEST 163e24772f2371e90dade33eff4667fae6b13850b83fde83f4a0c9bac29f49db; `benchmarks/gg-wp5-box-batch2` MANIFEST 1abe041eeb80140a82207c229c10b278ebf272976732251200fc78b7ace46330; `benchmarks/gg-wp5-box-batch1-one-ggg` MANIFEST 537a6c76e12f9d688e8c8539189e543207f59b2194f163d54f98307a6d96fdc9; `benchmarks/gg-wp5-third-order-9hosts` MANIFEST 6fdace98339c940022662f0e39ccd2fc67d95681a75843cb82dc7dae00dce662

The records themselves, their preregistrations, code, run files and logs are not shipped. Only the released per-graph values, the review's values and rows, and the summary statistics are copied.
