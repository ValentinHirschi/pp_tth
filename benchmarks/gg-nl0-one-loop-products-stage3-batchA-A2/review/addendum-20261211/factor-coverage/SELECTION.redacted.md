# Factor-coverage selection rule (gg n_l^0 stage 3, batches A and A2): written before any computation

Reviewer: Claude Opus 5.5 (claude-opus-5-5), account . Not fresh context: this session also wrote the stage-3 review (fa52e8ce) and the [gtg] sign audit (4580b8e2).
Brief: the coordinator's addition at 03:39Z. 30 released graphs contain a one-loop factor with no independent value anywhere. Uncovered factors U = {T18, T24, T25, T26, T31, T33, T35, T36, T37, T38, T54}.
Factor labels per graph: evidence/c1-parse-stage3.json (my stage-3 C1 parse; labels_from_t_end, family-matched against the producer's labels). Each of the 30 graphs contains exactly one factor in U; its other factor is in T01..T16.

## Rule
1. Minimal cardinality: every graph covers exactly one factor of U, so a cover needs at least |U| = 11 graphs. Take exactly one graph per factor in U.
2. Preference: the other factor of the chosen graph should already have an independent value. All 30 qualify, since T01..T16 are not in U. Among those, prefer a graph whose other factor has an independent value from my own engine in the stage-3 review (evidence/graph in gg-nl0-s3-review-vpUCYNqN).
3. Tie-break: the lowest numeric graph id.
The selection is computed by src/select.py from these inputs, and its output is written next to this file before any factor is computed.

## Computation and comparison
- Own engine: src/fac.py, src/assemble.py, src/gg.py, src/engine.py and src/alg.py, unchanged copies of the stage-3 review code. Grids: evidence/grids.json (the stage-3 c/n/l settings). Central value from c; e_mine as in stage 3.
- Both events (archived, 1TeV); all 8 blocks (mu = m_t or 1 GeV, helicity or helicity_ref_top, raw or exp); orders eps^-4..eps^1; Re and Im.
- Compared with the producer's released values (<private directory> and batchA2-values.json, read only) under the stage-3 tolerance rule: an entry passes iff |mine - the producer| <= T, T = max(3 u_DD, 3 e_mine, 1e-12 G), where G = max |the producer| of the block. A graph passes iff every entry passes at both events.
- Sign: per graph and event, the ratio mine/the producer at the leading non-zero order of each block is reported. A flip would fail the rule.

## Classification of all 30 (sibling standard)
A graph is factor-covered iff every one-loop factor in it has an independent value somewhere.
- The U factor: covered iff the chosen graph carrying that factor passes.
- The other factor (T01..T16): cite the covering record (my stage-3 review graphs, or the coordinator's statement that it is covered).
A chosen graph that fails leaves its factor uncovered, and every graph carrying that factor is "not covered".
