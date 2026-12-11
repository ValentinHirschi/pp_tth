<!-- redacted copy (sha256 of the original: 0a08f9da6f0b20fb0ef08dca0772c7ee32a41c6d05558ccf1200e82bc2aef47e); redaction rule: a path under a private file-system root -> '<private path>' | the reviewer's private working directory name -> '<review directory>' | the reviewer's crate name -> '<review crate>' | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>' | the reviewer's two-letter account label -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at ' | the reviewer's literal privacy-scan pattern -> a description -->
# Pre-registration: independent review (reviewer) of WP5 v5 batch-2 newly computed second-order hosts

Filed 2026-12-11 (UTC; file mtime authoritative) before any producer chart value, M, u_abs or host_piece_u of the
in-scope graph-events is read and before any integration is run. Written O_EXCL by the reviewer (Claude Opus 5.5,
fresh context, account reviewer).

Pinned inputs (sha256 verified before filing):
- producer record  W/milestones/gg-wp5-box-production-batch2.json  1084356ee2ba64b29378367ae0360be40dbeb308c08a079568ebcda8c8a895be
- quota receipt    <quota receipt>             4065d57c836cc915d9e276c2e70a3d2b9c3a47912e5f16afad8486a3c4f3b613
- routes           P/benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz (committed in P at ad7d3ec;
                   gzip sha256 3516bf31…, payload sha256 274c5418…, identical payload to the producer's routes input)
- events           P/benchmarks/qqbar-bridge-partners/fixtures/{archived,authors1tev}-point.json (the producer's events)
- Born reference   P public born_norm values (0.002745073616646907 archived, 0.00016286684918670032 authors1tev)
- convention anchor P/benchmarks/gg-wp5-box-batch1-one-ggg (released, reviewed batch 1; host D0464, same family X46cee4b052)

## 0. Disclosure: what I saw before filing
- Record key structure; texts of notes, commits, policy, branch; counts; the sign_controls block (deviation numbers,
  incl. D0492/D0499/D0156/D0158/D0162/D0164 pass with perm deviation <= 1.7e-11); the top-level pySecDec block
  (host-level d / e_psd / u numbers; for in-scope hosts: archived metric for all six, authors1tev metric for D0499 only).
- Non-value per_graph fields for the 36 in-scope graph-events: graph, graph_id, bubble, host, family, class, batch,
  event, lambda, K, route_label prefix and the status strings (which contain the producer's |c0|/M, U/M, pole-bound
  ratios). Routes: archived = "metric two-route, longitudinal single-route (route A)" for all six hosts; authors1tev =
  "single-route (route A)" for D0492, D0156, D0162, D0158, D0164 and "metric two-route ..." for D0499.
- The released batch-1 package README/verify.py (public in P), the batch-1 reviewer's PREREGISTRATION.md and the
  header of its numerator module (method description only; none of its code, fits, packages or numbers are used).
- The producer worktree README of gg-wp5-box-v5 and one job line (to identify the event files). Nothing is run from it.
- NOT seen: any in-scope per_graph chart value, M, u_abs, U_abs, host_piece_u, per-graph pySecDec numbers.

## 1. Route (independent of the producer's gg_crossline and of P's two_loop::crossline kernel)
R1 Graph and bubble identity. For each of the 18 graph_ids, look up its route in native-five by id: light-quark graph
   (closed pdg-1 loop on two V_74 vertices), ghost partner (pdg-9000005 loop on V_35, weight with loop sign -1, AutG 1),
   gluon partner (gluon loop on V_36, AutG 2). Check that all three share the same host (identical non-bubble edges,
   vertices, external attachments and momenta up to the bubble), and that the family/class match the dispatch.
R2 Host numerator (new Rust code, std-only, no P crate code linked; P is used as a data source only):
   own Feynman rules (Peskin-Schroeder, g_s = |g_Htt| = 1, Feynman gauge, i M = sum of diagrams): qqg i gamma^mu T^a,
   ttH -i, ggg f^{abc}[g(k1-k2)+...] (all incoming), top i(p/+m)/(p^2-m^2), gluon -i g/p^2. HV scheme: 4-dim external
   states/Born/polarisations (physical sum, opposite-beam reference), D-dim loop algebra with explicit Clifford
   representations (D = 6, 8, 10, 12; Tr 1 normalised to 4). Born = own 8 tree diagrams, exact SU(3) colour.
   Born gate: my Σ|B|^2 equals P's public born_norm to <= 1e-10 relative at both events, and the Born Ward identity
   (eps_i -> p_i) holds to <= 1e-10 relative, else the review is UNMET.
   Host: the light-quark route with the bubble edges removed; the dressed line carries T = g_{mu nu} (metric, power
   1+eps) or q_mu q_nu (longitudinal, power 2+eps). N_T(k; D) = 2 Σ_{pol,colour,spin} B_diag^* × host numerator,
   fitted exactly as a polynomial in (k^2, three linear propagator differences, the ISP k.n, n ⊥ host shifts) and in D
   (degree <= 3), validated at fresh points (max relative residual <= 1e-9, else that host-part is UNMET).
   Assembly prefactor (derived, not tuned): graph_X = i T_F c(D) G(eps) /(16 pi^2)^2 × J_X, c = -2(D-2)/(D-1),
   G = Γ(eps)Γ(1-eps)^2/Γ(2-2eps), J_X = ∫ d^Dk/(i pi^{D/2}) N_X / (E_1 E_2 E_3 E_q^{nu_X}), E = m^2 - p^2 - i0.
   Ghost and gluon partners per part from my own derivation of the one-loop self-energy pieces:
   ghost metric 1/(4(D-1)), long (D-2)/(4(D-1)); gluon metric (6D-5)/(4(D-1)), long -(7D-6)/(4(D-1)), times C_A/T_F
   relative to the light-quark (c, -c) pair. Charts: mu2=1 raw base; exp × e^{2 gamma_E eps}; mu=mt × (mt^2)^{2 eps}.
R3 Integration: pySecDec 1.6.6 (existing external library), thin driver only (generate, make, integrate, dump JSON).
   Packages per (family, part) with numerator coefficients as real parameters; FORM WorkSpace pre-set generously and
   form_optimization_level <= 1 for the two-ggg longitudinal build; make parallelism bounded. Host through eps^1.
   pySecDec conventions (normalisation, i0, non-integer power phase) are established first on analytic one-loop
   bubbles with powers (1,1) and (1+eps,1), (2+eps,1); a mismatch makes the route UNMET until resolved.
R4 Convention anchor (pre-declared): host D0464 at archived (released batch-1 values in P) is computed with the same
   X46cee4b052 packages. Only a single global factor from {+1, -1} may be inferred from it (the measure's i per loop);
   it is applied to every host of both families identically and disclosed. Any other mismatch = convention UNMET.
   All value assembly (fit, coefficients, bubble factors, charts) is in Rust; Python only drives pySecDec and compares.

## 2. Comparison rules (fixed now)
For each in-scope graph g, event e, chart c (4), part p ∈ {metric, longitudinal, graph}, order n ∈ {-4..0}:
  Delta = |prod - mine| (complex), u_prod = producer u_abs[n], u_mine = 3 × pySecDec error propagated linearly through
  the assembly + fit-residual bound, s = hypot(u_prod, u_mine), floor f = 1e-7 × M_mine(g,e,c,p), M_mine = max_n |mine_n|.
  PASS if Delta <= max(3 s, f); MARGINAL if Delta <= max(10 s, 10 f); FAIL otherwise. Graph-event verdict = worst entry.
Sign: CONFIRMED if the graph-event passes and the flipped hypothesis (-prod vs mine) FAILS on >= 1 entry with
  |mine_n| > 10 s. Bubble relation: producer ghost/gluon parts vs (C_A/T_F)c_X/c × producer light-quark part, exact
  series, rel <= 1e-12 of the largest coefficient (structural check, no integration). Chart transport: exact exp(l eps)
  transports to <= 1e-9 of the largest coefficient.
u audit: u_prod UNDERSTATED for an entry if Delta > 3 s and Delta > 3 u_mine; REFUTED (overstated) is reported as
  the ratio Delta/u_prod (no verdict change). If u_mine > u_prod for most entries, u_prod is "not testable below u_mine".
Near-cancellation: recompute the producer rule (per mu=mt chart and part: U/M <= 1e-3 while U/|c0| > 1e-3) from the
  producer values; CONFIRMED if the same chart/part set results and my |c0|/M_mine agrees with the producer's |c0|/M
  within the PASS rule on c0. Each label is listed verbatim.
Flagged 1 TeV (D0158, D0164, 6 graph-events): withheld under this rule whatever my values show, because the producer's
  status is not ok (U/M > 1e-3). If budget allows I compute my own 1 TeV values for these two hosts only to report
  whether the producer central values are consistent within their own u (audit only; verdict stays withhold).
## 3. Negative controls (each must FAIL against the producer, i.e. bite)
  NC1 flipped three-gluon vertex (one ggg vertex sign flipped; for two-ggg hosts the first ggg vertex): judged on all parts.
  NC2 mismatched external permutation: my host evaluated with p1 <-> p2 swapped in the numerator, compared to the producer.
  NC3 wrong bubble relation: ghost assembled with the gluon coefficients and vice versa.
  NC4 longitudinal dropped from the light-quark graph (graph = metric only).
A control that does not bite on a host is reported as non-biting there.
## 4. Release table rule
release: PASS on every chart/part/order, sign confirmed, u_prod not understated, producer status ok, no label.
release-with-label: as release but with labels: producer near-cancellation labels (verbatim); route label (verbatim
  producer route + "independently confirmed by this review"); MARGINAL entries only at orders with |mine_n| < 1e-3
  M_mine. withhold: any FAIL, MARGINAL elsewhere, producer status flagged, my route UNMET for that graph-event,
  or not computed within the budget. Ordering: X46cee4b052 end-to-end first, then X4d7f8148ea metric, then longitudinal.
## 5. Budget and conduct
<= 10.0 CPU-h total (rusage receipts of every run + a /proc watchdog over my process trees that hard-stops at 9.5
CPU-h cumulative), taskset -c 0-7, thread counts <= 8, 0 CHF cluster. Cargo only with CARGO_TARGET_DIR under
<private path> No deletion of any file, no edits or git writes in P, no producer binaries, no other
reviewer's packages, no board posts. Python with -B. Privacy scan of the producer record (home paths, user and host
names, account labels, e-mails, quota-receipt names) is reported as scrub items for the release steward.
