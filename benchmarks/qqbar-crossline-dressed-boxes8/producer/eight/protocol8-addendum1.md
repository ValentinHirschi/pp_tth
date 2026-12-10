# Addendum 1 to protocol8.md (after the independent review of the pilot; before any OLM value)
Written 2026-12-10 (host clock 08:19Z).  protocol8.md is unchanged.  Production of the six routes was running and is
NOT restarted: its central setting is already n = 80, lam = 8 (the review asks n >= 80, lam = 8).

Already seen when writing this (therefore not blind): the reviewer's D113/D120 values and differences
(REVIEW.md, runs/compare.json); the sign-condition scan (src/signcheck8.py, run before this addendum: holds for the
type-A routes D113, D114, D119, D120; violated (F0 < 0 on part of the simplex) for the type-C routes D115, D116, D121, D122).
Not yet seen: every OLM value; every route-A value of the six routes beyond D114/D115 archived500 spot checks of P3/P2.

1. Allowance (review gate G1), all eight graphs: d = max(internal spread over n64, K32/rho0.12, lam5; 3 |n64 - n80|) per
   component, transported linearly as before.  The pilot definition (internal only) is listed as the earlier value.
2. G1 coverage: for the 480 reviewer entries of D113/D120: |ours - reviewer| <= d (+ reviewer uncertainty where his
   own uncertainty exceeds the difference).  Uncovered entries are listed by key.
3. IND (gate G2): reviewer route vs ours, D113/D120, raw mu^2 = 1, per order, max component difference relative to
   the larger component of the reviewer's order: threshold 1e-6 (the L2 threshold of protocol8).  Values already seen.
4. OLM: scalar integer-power box (A, B, C, T at power 1, numerator 1) of the four one-loop box topologies, both events,
   route-A kernel at frozen settings n = 80 vs oneloopmaster (Rust/Symbolica, cached Python adapter oneloop_native 0.1.0,
   via with-symbolica).  Normalisation ours = (-1)^n x oneloopmaster x r_Gamma, fixed on the closed-form one-mass
   massless C0 (and B0), no box value used.  Threshold: abs <= 1e-7 x max_order |value| over eps^-2..eps^0 (as check M).
   Reach statement: TIRust and ninjars have no prebuilt Python binding here; building them (Symbolica workspaces) was not
   done (disk pool > 90 % full, two-worker limit).  The numerator-level integer-power control therefore stays MadLoop (M).
5. Per-route Laurent-level independent check for the six (review): not available from this producer; route L shares
   U/F, decomposition, subtraction and deformation with route A and is reported as a second route, NOT as independent.
   Applicability of the reviewer's closed form: by the sign condition above (direct for D114/D119; not as written for the
   type-C routes).
