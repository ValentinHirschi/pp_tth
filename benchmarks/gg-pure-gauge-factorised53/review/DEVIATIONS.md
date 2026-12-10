# Deviations from ACCEPTANCE-CRITERIA.md (recorded before any C4b prediction or comparison)

## 2026-12-10 C4b sample labels (written before computing any C4b value; producer C4b values still unopened)
Signature check (src/topsig.py on native-five routes) shows that four labels in the frozen C4b sample are wrong:
- D0697 (gluon) and D0313 (ghost) have current a0-G-H-a0 = abelian BOX (soft divergent), not an abelian triangle.
- D1806 (seagull) has current a0-H-G-a0 = abelian BOX (soft divergent).
- D0251 (ghost) and D0523 (gluon) have current H-nggg-nggg = non-abelian TRIANGLE, not the top self-energy current.
- D0519 nggg-H-nggg = non-abelian box (label correct); D0897/D0900/D3494 shared-gggg (correct).
The criteria themselves say soft boxes are blind unless a soft-safe method is implemented. Resolution, fixed now:
(1) keep every frozen id; D0697/D0313/D1806 are attempted only if a soft-safe method is implemented, else reported
    as NOT independently checked by C4b (they remain covered by C4a at 500 GeV / opposite-beam only);
(2) add, to meet the sub-class intent (abelian triangle, self-energy, ghost and gluon loops, seagull at top ref):
    D0699 (gluon, a0-H-a0-G), D0315 (ghost, a0-H-a0-G), D0716 (gluon, H-a0-a0-G self-energy),
    D0326 (ghost, H-a0-a0-G), D1807 and D1819 (seagull, top reference and opposite beam);
(3) since each current is linear in the gauge-side vector, I compute the current once per signature and apply it to
    every graph with that signature (all non-soft signatures if time allows); every such graph is a prediction.
Engine calibration (not blind w.r.t. public numbers, independent of the producer): same top-side engine with the
quark-bubble gauge factor A_q = -(d-2)/(d-1) (= A_gl/R_gl from bubbles.py) against the PUBLIC quark-bubble x
current values (production.json.gz, 500 GeV, opposite beam, mu=m_t and mu^2=1).

## 2026-12-10 ~08:50Z after C4b unblinding (NOT blind)
C4b predictions frozen 08:47Z (hashes in PREDICTIONS.sha256) and compared. For the two 1 TeV box currents
(nggg-H-nggg, ngggg-H-ngggg) my own convergence estimate |N120-N90| is 10-40x larger than |mine - producer|, so
those comparisons are inconclusive at the frozen precision. A refinement run of MY engine at N = 120/160 for these
two currents at 1 TeV only is made AFTER seeing producer values; it is reported as a non-blind precision refinement.
Reference zeros (producer |f| <= 1e-30 GeV^-2 at the opposite beam) are judged by the C5 zero criterion (mine exactly
0), not by the relative tolerance, which is meaningless for a graph of size 1e-43.
