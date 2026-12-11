<!-- redacted copy; original sha256 0ce8e78282525c495ae7c4a9a2e5cfc869fe1c87926f41e2d90fbcf526b929f4; redaction rule as in fixtures/provenance.json -->
# Independent review of the gggg one-loop-product graphs (D3630, D3634, D3651, D3658): pre-registration

Reviewer: the reviewer (implementation sub-agent, Claude Opus 5.5), dispatch 2026-12-11T09:12Z. Written 2026-12-11T09:23:56Z, O_EXCL, BEFORE
opening any of the producer's value records (gg-nl0-gggg-one-loop-products-A.json, -v2.json). Read before this file: the producer's
pre-registration md (methods only, sha256 802f7da5...), public inputs (native-five routes, events, pgengine.py
conventions), my own route-B code (conventions only), the released batch-A package (controls D2728, D2739 only).
the producer's crate, directory and feynquad are not used or read. the producer is not contacted.

## Scope
Graphs D3630 (T42 x T03), D3634 (T41 x T04), D3651 (T42 x T01), D3658 (T41 x T02); events archived (500 GeV, m_t 173.3)
and 1TeV (m_t 175); 8 blocks (mu^2 in {m_t^2, 1} x refs {helicity, helicity_ref_top} x {raw, exp}); orders eps^-4..eps^0.
Observable f_G = sum_{hel,col} B^* M_G (GeV^-2), bare HV, D = 4-2eps, Feynman gauge, P&S rules, g_s = |g_Htt| = 1,
iM = sum of diagrams, raw measure (i/16pi^2)(mu^2)^eps d^Dk/(i pi^{D/2}) per loop, exp = exp(2 gamma_E eps) x raw.

## Engine (all values from pure Rust + existing libraries; no value-producing Python)
E1 Rust crate (own code, CARGO_TARGET_DIR under <private path> only): parses routes/events; walks the top line
   (particle-flow convention of the routes); one segment per loop variable; D-dimensional Clifford matrices
   (D = 4,6,8,10,12; extra gammas i gamma5 x sigma_k), partial trace over the extra factor (residual recorded, must be
   <= 1e-12 relative); numerator coefficients in (k^0..k^3, mu_perp^2) by exact finite differences (rank <= 2);
   mu_perp^2 coefficient = sum over ALL extra directions / (D-4); D-polynomial fitted on D = 4..10 (deg <= 3) and
   checked at D = 12 (<= 1e-10 relative).
E2 gggg vertex: full P&S rule, all three f f x (g g - g g) structures, colour and Lorentz coupled; graph = sum over the
   3 structures of (explicit SU(3) colour tensor) x (Lorentz chain). Colour by explicit SU(3) (Gell-Mann/2, f from
   [T^a,T^b] = i f T^c). Born gg -> ttH: own 8 diagrams (6 top-line orderings + 2 s-channel ggg), full colour.
E3 Tensor integrals: route T = TIRust supplied_tensors (OneLOop convention; invariants snapped to 0 / m^2 within 1e-9
   relative BEFORE every call; exact supplied invariants), route N = NinjaRS ninjars-tensors (shifts built from the
   event momenta; before every call the external momenta are snapped on shell (energy recomputed) and the relative
   deviation of every invariant from its snapped value is recorded). raw = r_Gamma x OneLOop output. mu^2 moments:
   NinjaRS mu_powers = 1 directly; TIRust via dimension shift (unit checked against NinjaRS and the analytic
   triangle value -1/2 at eps^0). Central = route T; route N is the cross-check.
E4 O(eps^1) of T41/T42: pySecDec 1.6.6 (thin driver only: generates/integrates the scalar triangle C0 and the
   rank-1 moments int k.q_j for the two independent shift vectors; kinematics as real parameters), orders eps^0 and
   eps^1 (poles must vanish), mu^2 dependence applied in Rust. Cartesian components assembled in Rust.
   pySecDec eps^0 is cross-checked against TIRust/NinjaRS.
E5 Graph assembly: M_G = -i w (i/16pi^2)^2 ubar [factor_1 S_tree factor_2] v x colour; f_G = sum B^* M_G; blocks by
   (mu^2/m_t^2)^{2 eps} and exp(2 gamma_E eps) in Rust.

## Pass criteria (fixed now)
A1 Ward: tree g g g -> t tbar (16 diagrams incl. the gggg one, full colour) with e_i -> p_i for each gluon (others
   physical): max|M_ward| / max|M| <= 1e-12 over colours/helicities; Born g g -> t tbar H likewise <= 1e-12. Bose
   symmetry of the gggg vertex under all 24 leg permutations <= 1e-14.
A2 Controls (engine end-to-end): D2728 (T03 x T01) and D2739 (T02 x T04), released batch A, both events, 8 blocks,
   orders eps^-4..eps^0: |the reviewer - released| <= max(3 u_rel, 1e-9 G), G = block max |f|.
B1 Library: |T - N| per integral component <= 1e-9 x max component of that integral; pySecDec eps^0 vs T <= 1e-8
   relative (moment max) and within 5 x pySecDec's error estimate if that is larger; pySecDec poles <= 1e-10.
B2 Structural: graph orders eps^-4..eps^-2 <= 1e-12 G for all 4 graphs (T41/T42 poles <= 1e-10 of their eps^0 max).
C  Comparison with the producer per graph/event/block/order eps^-4..eps^0 (complex modulus):
   agree iff |the reviewer - the producer| <= T = max(3 u_producer, 3 e_reviewer, 1e-12 G), e_reviewer = |T-route - N-route| at eps^-1 and, at eps^0,
   that plus the pySecDec error propagated linearly. u coverage: |the reviewer - the producer| <= u_producer + e_reviewer.
D  Negative controls (each must fail clearly, i.e. exceed the relevant tolerance by >= 100x):
   N1 gggg vertex sign flipped -> Ward (A1, ggg->ttbar) fails and graph comparison C fails;
   N2 one colour structure (the third, f^{ade}f^{bce}) dropped -> A1 and C fail;
   N3 O(eps^1) triangle moments replaced by (1 + 1e-4) x value (and separately by 0) -> C at eps^0 fails, eps^-1 unchanged.
E  Audit of the producer's disclosed items (Q2 1.43x at 1 TeV on 3 moments; P6 +-1 ulp; Q3 scope; step-1 float_roundtrip) and
   of u coverage, from the records only.

## Release-table rule (per graph)
release: C agrees at every event/block/order and u_producer covers |the reviewer - the producer| (+ e_reviewer) everywhere, no open disclosure.
release-with-label: C agrees everywhere but u coverage holds only with e_reviewer, or a disclosed the producer item remains (label
   states it exactly). withhold: any C disagreement, or any failed A1/A2/B2 control that touches the graph.

## Budget and rules
<= 5 CPU-h (rusage), <= 8 cores pinned (taskset, RAYON/OMP threads), detached jobs with PID files, waits < 30 min,
python -B, delete nothing, no secrets, Symbolica only through the wrapper (licence present: no lock taken), cargo only
with CARGO_TARGET_DIR under <private path>, P read-only, no cluster.
