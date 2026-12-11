<!-- redacted copy (sha256 of the original: 684023a3c26604de114f4a97aab55dfbddd3394563a6d3fdb4fb13861caad048); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at ' -->

# Pre-registration: independent review of gg n_l^0 stage 3 batch B2 (28 graphs, events archived and 1TeV)
Registered 2026-12-11T08:29:33Z, before reading any producer numerical value of B2 (only the graph list of the B2 record and the public handoff factor labels have been read).
Reviewer: Claude Opus 5.5 (independent account). Subject: milestones/gg-nl0-one-loop-products-stage3-batchB2.json, sha256 cd88b26b20678954327d872987d40efa58cc2efdb44e4abd30ed8631fcfdcf70.

## Engine (my own; no producer code, no producer factor store read for values)
Unchanged copies of my B1-review engine (src/gg.py, alg.py, engine.py, coll0.py, fac_b1o3.py settings c/n/l, assemble_o3.py), factor orders eps^-2..eps^3:
- bubbles T01, T02, T05-T08, triangles T03, T04, T13-T16: integrate_poly (stage-3 grids c/n/l);
- a3 = 0 triangles T09-T12: coll0 (analytic moments, c/n/l = Cauchy r 0.2/0.3/0.15);
- IR-finite boxes [ttgt] T31-T38: integrate_poly box grid c/n/l.
IR-divergent boxes [gttg] T27-T30, T49-T52 (eps^-2): my engine has no IR box integrator, and the rules forbid new value-producing code. For them I drive existing libraries only:
my own numerator (Numerator fit in (k0..k3, mu^2), D = 6..14, continued to D = 4 - 2 eps) contracted with the libraries' raw tensor integrals I^(j)[n0..n3], j = 0, 1:
  route LT: TIRust supplied_tensors (supplied invariants, snapped by my relative rule: 0 or m^2 if within 1e-9 x max(1, |s|, m^2), units m_t = 1) - central;
  route LN: NinjaRS ninjars-tensors driver (it forms invariants from my shifts; precondition checked before the call: every computed invariant is within 1e-12 relative of its exact value 0 / m^2 or at least 1e-6 away, so its absolute 1e-9 snap acts like my relative rule in m_t units).
These give the box factor through eps^0 only. Consequence (declared now): graphs with a [gttg] box and an eps^-2 partner (D1334, D1336, D1340, D1341) get an independent value at graph orders eps^-4..eps^-2; the other 16 [gttg] graphs at eps^-3..eps^-1. Higher orders of these 20 graphs have NO independent value.
Library-route validation before any comparison with producer: LT and LN against integrate_poly / coll0 on all non-[gttg] factors of B2 at eps^-2..eps^0 (both events), required agreement <= 1e-8 relative per factor (else the library route is not used and the affected orders count as uncovered).
e_mine: integrate_poly / coll0 factors: c/n/l spread (as in B1); library boxes: |LT - LN| per entry plus 1e-10 x max|factor|.

## Sample
All 28 B2 graphs at both events (no sampling).

## Comparison (stage-3 rule) and decisions
Entries: graph, event, 8 blocks (mt|1 x helicity|helicity_ref_top x raw|exp), orders eps^-4..eps^1 that I can reach, Re and Im.
G = max |B-sub| of the block. u_producer = producer's per-entry release uncertainty u of the B2 central value (Amendment 3: |B - subN45| for boxes; if producer gives only a_B, a_B).
R1 (independent check): entry passes iff |reviewer - producer| <= T = max(3 u_producer, 3 e_mine, 1e-12 G). Graph-order passes iff all its entries pass.
R2 (u honesty, item d): entry is u-honest iff |reviewer - producer| <= max(u_producer, 3 e_mine, 1e-12 G).
Release per graph, event, order: release-with-label if R1 and R2 hold; WITHHOLD if R1 or R2 fails, or if I have no independent value at that order.
T10/T11 rule (item c): every B2 graph with T10 or T11 that I can reach at eps^1 at 1TeV is compared there directly; any disagreement (R1 or R2) withholds that order.
Sign (item b): leading-order ratio reviewer/producer per block must be +1 (within 1e-6) for all 28 graphs at both events; a ratio near -1 is a sign flip.
Negative controls (must FAIL R1 at the leading graph order for every graph): (N1) my box factor multiplied by -1; (N2) my box factor complex-conjugated (i0 flip) - N2 is biting only where the leading order has a non-negligible imaginary part, reported per graph.
Poorly determined boxes and coarse graphs (item d): reported with |reviewer - producer| / u_producer per order for every flagged key and graph.
