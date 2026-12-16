# Preregistration (public transcription)

Two stages were preregistered before code, builds or numbers of each stage. The originals with their freeze times and
seals are retained with the maintainers' records; this file transcribes their criteria without internal locators.

## Stage 1: gates of the original evaluation (frozen before code)
Target, accounting and charts as in `README.md`. All gates must pass; exit 0 only if all pass.
E0 all 12 manifest inputs present, sizes and sha256 equal, nothing else read. E1 momenta and m_t bitwise equal to the
pinned point; mu^2 = 30625 exactly; second scale mu^2 = 1. E2 72 distinct IDs = 46+18+2+6, disjoint, equal to the
census and the confirmed partition; anchors disjoint. E3 76 graphs x 8 charts; headline file exactly orders -4..1.
B1 Born vs one-loop fixture <= 5e-12 (total and 16 helicities by label), beam vs top <= 1e-14. B2 Born Ward <= 1e-24.
R1 f coefficients real-only, d imaginary-only (exact). R2 max|Im W_f|, max|Re W_d| <= 1e-60 max|W|, both non-zero.
R3 Euclidean series imaginary part <= 1e-60 of its scale. R4 leading |2Im| <= 1e-60 |2Re| with 2Re != 0.
R5 |2Im(L+1) - 2 pi 2Re(L)| <= 1e-60 |2Re(L)|.
Z every chart: eps^-4 zero for all 76; A18 planar leading eps^-3 (D0069-71, D0073-75, D0124-135); the other 36 planar
and all 10 self-energy graphs leading eps^-2; D0837/D0838 beam exactly zero, top eps^-2; six nonplanar graphs exactly
zero; anchors D0064/D0067 eps^-2, D0311/D0313 beam zero, top eps^-2; below the leading order exact zeros, 2Re non-zero
from the leading order to eps^1. W exact Ward C4b (27 planar sides) and C4a (6 self-energy sides incl. D0064) to eps^2;
dropping D0373 / D0064 must break it. F 24 sides with a d part form 12 exact pairs. S exact SU(N): the six nonplanar
routes give the zero polynomial; every other separable route non-zero and equal to Gell-Mann at N=3 (<= 1e-60).
I rotation and boost (beta 0.3) <= 1e-12. P 256 vs 384 bit <= 1e-50 of the graph-chart scale. G6 sum of components =
per-helicity contraction <= 1e-60. T q-only top non-zero, beam zero. Calibration at 500 GeV: C1 masters <= 1e-58,
97/97 exact map, gamma exponent 2; C2 form factors eps^-4..1 <= 1e-30, longitudinal <= 1e-23; C3 76 x 8 x eps^-4..1
values <= 1e-13 of graph-chart scale, published zeros exact, Born <= 1e-13, D0064/D0067 vs public union <= 1e-12;
Q2 eps^2 form factors <= 1e-30 (form-factor only).
Tampers X0-X23, each with named gates that must fail. Outcome: X1 failed (see `ADDENDUM.md`).
History: an earlier attempt failed its N3 and N4; Z and R1-R5 were written after those failures were known.

## Stage 2: repair criteria (frozen before the repaired build)
- W2 own-side Ward witness: exact own Ward combination per side; W detects a side's sign iff its own combination is
  non-zero; D0069 own zero, D0373 own non-zero. New tampers X24 (D0373 sign) and X25 (1 TeV-only D0069 graph sign).
- Exact coverage: each tamper case must reproduce an exact failed-gate list and exactly 32 evaluated gates (1 for the
  two declared E0 short circuits); deterministic tamper record replayed byte for byte; `calibrate` exit 0 / 6;
  real missing and changed input files on adverse copies must fail exactly E0 (run exit 3, calibrate exit 6).
- verify: external release root (sha256 of MANIFEST.sha256), sorted unique manifest equal to files present, modes and
  sizes from the inclusion map, byte-identical recomputation, all gates, tamper replay; negatives: shortened and
  duplicated manifest, omitted tamper record, extra file, documentation altered with refreshed manifest, wrong mode,
  corrupted and missing quarantine file, each exit 5.
- G7 direct per-helicity contraction before weight pruning for all graphs, charts and orders -4..2, zero rows in
  absolute terms against the chart reference scale, six colour zeros discharged by S, coverage counters; IP zero rows
  and split headline / eps^2 scales for I and P; E4 exact quarantine identity; C2H headline-only denominators (eps^2
  separate, diagnostic); S2 76 routes once each and the exact inseparable set.
- Launcher with silent licence check for every invocation; integer Borwein depth with exact proof; labels for
  measured agreement, zeros, rounding, sensitivity and shift; failed predictions in a public addendum.
- Regression predictions: all headline and quarantine cells string-identical to the earlier outputs; exact failed
  sets per tamper (one, X24, failed; see `ADDENDUM.md`); comparator rejects a perturbed baseline and the X25 values.
