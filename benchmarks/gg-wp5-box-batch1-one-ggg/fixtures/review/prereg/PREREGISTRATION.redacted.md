<!-- redacted copy (sha256 of the original: 63e8b2bfa1361fd32280d5535e51e753e00eb5956eb889d002e1021375d27c19); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at ' -->

# Pre-registration: independent review of WP5 v5 batch-1 production (producer)

Filed 2026-12-11 (UTC; file mtime is authoritative), O_EXCL, before any producer numerical value is compared.
Reviewer: Claude Opus 5.5, fresh context, independent account.
Dispatch: coordinator 2026-12-11T08:22Z (quota receipt <quota receipt> sha256 37dbb41e...).
Producer artifacts (read-only, sha256 verified before filing):
- W/milestones/gg-wp5-box-production-batch1.json  79ece55777707a7afcbb1e95b7f101ee710a85260d7cb4382b328c9dfbdf93ba
- W/milestones/gg-wp5-box-production-batch1-addendum-r3.json  e587f1311847b4417995b93933677f9cf9cc29aab2b6280d9b67269b50ac7831

## 0. Disclosure: what I saw before filing
- The record's key structure; texts of failed_or_unmet_first, notes, policy, costs; gate.selection and gate.result
  (this printed gate-host numbers for D0466/D0159: M per bubble, host piece u, K-check numbers, rho_ratios,
  metric/long pySecDec agreement d and e_psd, and near-cancellation label texts for D0159).
- Non-value fields of per_graph (graph, graph_id, bubble, host, family, class, event, status strings). The status
  strings include producer's own numbers for flagged entries (e.g. D0466 authors1tev: max U/M = 20, pole-bound ratios 4.7/5.8,
  |c0|/M = 2.8, metric near-cancellation |c0|/M = 0.012).
- The chart structure (keys only): charts archived|mu2=1|{exp,raw}, archived|mu=mt|{exp,raw} (authors1tev analogues),
  parts graph/metric/longitudinal, value[order] = [re, im] for orders -4..0, u_abs[order], U_abs, U_over_M.
- NOT seen: any per_graph chart value, M, host_piece_u, pySecDec values, sign_controls values, born_calibration values,
  addendum r3 contents beyond its key names.
My identity check (native-five by graph_id, done before filing): the 30 computed graphs group exactly as in the
dispatch (D0847 is the gluon-loop graph of host D0477; hosts.jsonl agrees once looked up by id).

## 1. Route (independent of producer's gg_crossline / v5 code; producer's worktree is not read or run)
R1. Host network: for each host I take the native route of its light-quark graph (native-five), remove the quark-loop
    bubble edges and join the two outer gluon ends with T_{mu nu} = g_{mu nu} (metric part, dressed power 1+eps) or
    k_mu k_nu (longitudinal part, power 2+eps), k the dressed momentum. Feynman rules (Peskin-Schroeder, g_s=|g_Htt|=1,
    i M = sum of diagrams, Feynman gauge, HV: 4-dim external states and Born, D-dim loop algebra), as in my WP3/WP4
    reviews (numA conventions) and my T1-review network evaluator (numcheck6), whose D=6 algebra was validated today.
R2. Numerator: N(k) = sum_{hel,colour} 2 B^* x (host network with the T insertion), evaluated numerically with explicit
    D-dim Clifford matrices (D = 6, 8, 10; Tr 1 normalised to 4), Born and helicity states as in my T1/sign-audit kinS
    (public kin.py conventions), exact SU(3) colour. N is fitted exactly as a polynomial in
    (k.q_i, k^2) [package variables] and in D (degree <= 2), and validated at fresh points and at D = 12.
    Pass criterion for the fit: max relative residual at fresh points <= 1e-8 (else the host is UNMET for my route).
R3. Integration: pySecDec 1.6.6 (existing external library, <private path>),
    LoopIntegralFromPropagators with the host propagators, dressed power 1+eps / 2+eps, numerator coefficients and
    kinematics as parameters, contour deformation, requested through eps^1 (or what is needed for eps^0 after the
    bubble factor). One package per (topology class, part); hosts of a class map onto the template by an exact
    relabelling of (p1,p2,pt,ptb) and an affine loop-momentum map, both verified by exact propagator matching.
R4. Assembly: bubble coefficients and the gluon/ghost/light-quark relation from my WP3/WP4 code (c(D), cg, cL, G(eps),
    C_A/T_F), raw mu^2 = 1 base, charts by exp(2 gamma_E eps) and exp(2 ln(mt^2) eps) transport (mt = 173.3 archived,
    175.0 authors1tev). Overall i-factors per numA conventions; absolute normalisation tied to my own Born calibrated
    against public kin.py (Born check: relative agreement <= 1e-10 or the review is UNMET).
Python use (disclosed): Python only builds the numerator polynomial (tree-level algebra, no integration), drives
pySecDec, and compares. All loop-integral values come from pySecDec. If the coordinator rules this out, the route is
withdrawn and the review reports UNMET rather than substituting another method.

## 2. Comparison rules (fixed now)
For every graph g, event e in {archived (10 hosts), authors1tev (D0505, D0494, D0159, D0165)}, chart c (4),
part p in {metric, longitudinal, graph}, order n in {-4..0}, complex value:
  Delta = |producer - mine|, s = sqrt(u_producer^2 + u_mine^2), u_producer = producer's u_abs[n], u_mine = 3 x pySecDec combined error
  (propagated linearly through the assembly) + fit residual bound, floor f = 1e-7 x M_mine(g,e,c,p), M_mine = max_n |mine_n|.
  PASS if Delta <= max(3 s, f); MARGINAL if Delta <= max(10 s, 10 f); FAIL otherwise.
Graph-event verdict = worst entry. The raw mu^2=1 chart is the primary comparison; the other three charts are also compared.
Sign (item b): the graph-event sign is CONFIRMED if the graph-event passes AND the flipped hypothesis (-producer vs mine) FAILS
on at least one order with |mine_n| > 10 s. For D0159, D0165, D0166 (producer perm control failed) this is the definitive
resolution: confirmed means producer's archived (and D0159/D0165 1 TeV) values carry the right sign and are accurate within u_producer.
Negative controls (each must FAIL against producer, i.e. bite, for every host it is applied to; a control that does not
bite is reported as a non-biting control and the corresponding check is weakened in the record):
  NC1 flipped 3-gluon vertex: overall sign of one ggg vertex flipped (equivalent to -1 per host).
  NC1b mixed ggg orientation: loop-edge momenta in V_36 taken outgoing while the beam momentum stays incoming.
  NC2 wrong host: producer's graph compared with my value of the pt<->ptb (or p1<->p2) partner host of the same family.
  NC3 wrong rho: gluon graph assembled with the ghost relation coefficients and vice versa (cg, cL swapped between
      gluon and ghost); also light-quark built with metric-only (no longitudinal) piece.
Uncertainty audit (item c): u_producer is UNDERSTATED for an entry if Delta > 3 s while Delta > 3 u_mine (my route is precise
enough to tell). producer's rho_class factor (6.8/7.7) is audited by reporting Delta / |G80-G64| proxies where producer states them
(only u_abs is read) and the fraction of entries with Delta > u_producer / rho_class. Pole bounds: for orders -4..-1 the
same rule. Near-cancellation labels (D0464, D0494 and any other): confirmed if my |c0|/M_mine in the labelled chart is
< 1e-2 consistently with producer's label condition (U/M <= 1e-3 while U/|c0| > 1e-3) evaluated with my own values.
1 TeV withholds (item c): the six non-converged authors1tev host-events (D0466, D0477, D0464, D0471, D0160, D0166) are
WITHHELD at 1 TeV whatever my values show if producer's own status for them is not 'ok' (U/M > 1e-3); I do not compute them.
X3e34784514 (item d): D0462, D0474, D0490, D0502 (12 graphs, 24 graph-events) must be 'not computed' in producer's record
and are WITHHELD; I confirm from the record and native-five that these hosts need third-order endpoint subtraction
only by reading the record (no computation).
## 3. Release table rule (item e)
release: graph-event PASS on all charts/parts/orders, sign confirmed, u_producer not understated, producer status ok, no label.
release-with-label: as release but producer or I attach a label (near-cancellation; producer sign control failed but
  independently resolved; longitudinal verified only by my route; archived-only with 1 TeV withheld), labels listed exactly.
withhold: any FAIL, producer status not ok and not resolved, not computed, 1 TeV non-converged, or my route UNMET for it.
MARGINAL entries: release-with-label only if MARGINAL entries are confined to orders where |mine_n| < 1e-3 M_mine;
otherwise withhold.
## 4. Budget and conduct
<= 10 CPU-h from rusage receipts, <= 8 cores (taskset), RAYON/OMP threads <= 8, wall caps kill the process group.
Cargo not used unless needed (then CARGO_TARGET_DIR under <private path> only).
No deletions, no git writes, producer's worktree untouched, no cluster.
