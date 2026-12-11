<!-- redacted copy; original sha256 802f7da57fedd9ef3c12759e96712ffaf316c227bd932853b1ed88e955f8b2e7; redaction rule as in fixtures/provenance.json -->
# Pre-registration: gg n_l^0 gggg one-loop products, option B (v6b), worker the producer

Filed 2026-12-11 before any comparison or any graph value was computed. This text is not edited after filing; a
copy is written O_EXCL to W/milestones/gg-nl0-gggg-B-preregistration.md and its sha256 is quoted in both records.

## Scope
Graphs (cell gg-two_loop_born-0): D3630 (T42 x T03), D3634 (T41 x T04), D3651 (T42 x T01), D3658 (T41 x T02).
Control graphs (control a, released stage-3 batch B1): D1335, D1347.
Events: archived, 1TeV (stage-2 events.json). Blocks: the 8 stage-3 blocks
{mt,1} x {helicity, helicity_ref_top} x {raw, exp}. Conventions: stage-3 (bare HV, D = 4 - 2 eps, Feynman gauge,
P&S rules, g_s = |g_Htt| = 1, f_G = sum_{hel,col} B^* M_G in GeV^-2, graph = weight x (i/16pi^2)^2 x sum / m_t^2).

## Engine (step 1, all values from Rust)
Crate `<private directory>` (new, standalone; no Python produces values). Per factor: numerator by explicit
D-dimensional Clifford matrices (D = 4, 6, 8, 10; loop momentum extra component = mu), least-squares fit to monomials in
(k^0..k^3, mu^2), D -> eps interpolation (non-mu coefficients from D = 4..10, mu^2 coefficients from D = 6..10);
tensor integrals from two libraries: route T = TIRust `supplied_tensors` (invariants snapped with the relative rule in
Rust before every call), route N = NinjaRS `ninjars-tensors` (shifts; NinjaRS snaps internally). Both in OneLOop
normalisation, converted raw = r_Gamma x output; TIRust mu^2 moment I^(1)_D = -eps I_{D+2}.
gggg vertex (P&S, g = 1), legs (a,mu),(b,nu),(c,rho),(d,sigma) in the route's leg order:
-i[ f^{abe}f^{cde}(g^{mu rho}g^{nu sigma} - g^{mu sigma}g^{nu rho}) + f^{ace}f^{bde}(g^{mu nu}g^{rho sigma} - g^{mu sigma}g^{nu rho})
   + f^{ade}f^{bce}(g^{mu nu}g^{rho sigma} - g^{mu rho}g^{nu sigma}) ],
evaluated as three colour x Lorentz structures, each with its own factor numerator and colour tensor, summed at the
end. Project reference for this rule: benchmarks/gg-pure-gauge-factorised53/producer/pgengine.py (CHANNEL_PAIRS,
CHANNEL_COLOUR, block_terms 'gggg').

Graph orders delivered in step 1: eps^-4..eps^-1. An order is reported as complete only if every product of factor
orders contributing to it is known (factor orders known -2..0; lead of each factor = lowest order with max-entry above
1e-12 x the factor's largest entry; complete orders <= min(lead_0, lead_1)). Orders not complete are not reported.

## Pass rules (step 1)
P1 routes: per graph, event, block and reported order, |T - N| <= 1e-9 x G, G = max over the block's reported orders of
   |T|. Central value = route T; u = max(|T - N|, 1e-12 x G).
P2 numerator fit: max relative fit residual <= 1e-10 for every factor, structure and D.
P3 control (a): D1335, D1347 at both events, all 8 blocks, orders eps^-4..eps^-2 (the library limit: factors lead
   eps^-2, factor orders known to eps^0) agree with the released B1 central values within max(3 u_rel, 1e-9 x G_rel)
   (u_rel the released u, G_rel = max |released| over the block's six orders), for both routes. eps^-1 and higher are
   not reachable with eps^-2..eps^0 libraries and are not claimed.
P4 control (b): tree g g g -> t tbar (16 diagrams, explicit SU(3) colour, gggg in three structures), with eps_1 -> k_1
   and eps_2, eps_3 transverse: max over colour and Dirac entries of |(p3+m) M (p4-m)| <= 1e-12 x the same norm with a
   transverse eps_1, at 3 kinematic points. The Born g g -> t tbar H Ward identity (eps_1 -> p1) also <= 1e-12 at both
   events. The gggg factor sum over structures must also satisfy P4 when assembled from the same vertex function used
   in the loop numerators (one code path).
P5 control (c), negative: with the gggg sign flipped, and separately with any one of the three colour structures
   dropped, the gggg Ward ratio of P4 must exceed 1e-3 (the check is sensitive); the graph values must change.
P6 control (d): invariants moved by +1 ulp and by -1 ulp (each invariant independently, all moved together per run):
   with the relative snap, route T results bitwise or <= 1e-13 x G relative stable; NinjaRS with shifted shift vectors
   stable to <= 1e-12 x G. The unsnapped path (TIRust supplied invariants passed without snapping) is expected to fail
   (non-success status, non-finite or > 1e-6 x G deviation) for at least one on-shell configuration; whatever happens
   is reported as measured.
P7 structural: the gggg factors (T41, T42) have pole coefficients <= 1e-12 x their eps^0 maximum (finite, lead 0, as
   measured in scoping) and the partner factors (T01-T04) have eps^-2 <= 1e-12 x their eps^-1 maximum.

## Pass rules (step 2)
Q1 route 2 (new Rust Feynman-parameter quadrature) reproduces the eps^0 term of every scalar and rank-1 T41/T42 tensor
   integral needed, at both events, against TIRust and NinjaRS to <= 1e-10 relative (to the largest component of the
   integral).
Q2 routes 1 (RustFlow AMF) and 2 agree at O(eps) within their combined stated errors (and not worse than 1e-8 relative).
Q3 analytic check: route 2 reproduces a known O(eps) closed form of a massless or equal-mass scalar triangle to <= 1e-10
   relative.
Q4 graph eps^0 then assembled per graph with u = combined (library eps^0 route difference + O(eps) route difference +
   fit) uncertainty propagated linearly.
If any rule fails, the failure is listed first in the record (`failed_or_unmet_first`) and not hidden or re-tuned.
