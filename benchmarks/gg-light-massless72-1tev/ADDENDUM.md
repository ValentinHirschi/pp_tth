# Scientific addendum: failed predictions, exposure and scope

## Failed preregistered predictions (preserved, not rescored)
- **N3** (earlier attempt): "planar class starts at eps^-3" failed: 18 planar graphs start at eps^-3, 36 at eps^-2.
  Replaced afterwards by gate Z, written after the failure was known (not a blind prediction).
- **N4** (earlier attempt): "helicity-summed W real" failed: W_f is real and W_d imaginary. Replaced afterwards by
  R1-R5, written after the failure was known.
- **X1**: flipping the sign of the whole side D0069 was predicted to fail the Ward gate W. It does not: D0069's own
  Ward combinations (A1+A2, E211+E212, both colour parts, re and im) vanish exactly through eps^2 in the shipped
  reduction, so W cannot see its sign. The flip is caught by C2, C2H, C3 (both parts) and Q2. Gate W2 now reports all
  nine planar sides for which W is sign-blind. C2/C2H/C3/Q2 catch X1. G6/G7/I/IP/P catch X25, a downstream D0069
  value flip only. They share the form factors.
- **X24** (repair prediction): flipping the sign of side D0373 (non-zero own Ward contribution) was predicted to fail
  exactly C2, C2H, C3 (both parts), F, Q2 and W. W2 failed as well, because its flip-detection witness presumes an
  untampered zero Ward total. Recorded as a failed exact-set prediction; the regression set is the observed set.
Every other tamper case reproduced its frozen exact failed-gate list and gate count on the first run.

## Exposure
The repair criteria were frozen after reading the earlier gate list, tamper outcomes, review findings and the
earlier README numbers, but before any repaired build or new number; criteria about old behaviour are regression
criteria. Every revised headline cell (3648 = 76 x 8 x 6, with sensitivities and reference shifts) is string-identical
to the earlier central values; the quarantine file, tables and component dump are byte-identical. Only metadata
(schema, conventions text), the checks report and the calibration report changed.
A later factual repair changed only documentation, two conventions strings, the W2 meaning text and the digests
that depend on them; all numerical strings, the calibration report, quarantine, tables and component dump are again
identical.

## Scope
One stored point; bare single graphs; Feynman gauge; reference dependent; no channel total; no gauge-invariance,
completeness or flavour-multiplicity claim; no extrapolation. The 500 GeV calibration measures agreement with a
binary64 table and does not bound a 1 TeV systematic. eps^2 is quarantined, uncalibrated and never promoted; an
independent amplitude-level calibration would be needed first. Relocation evidence covers one host and toolchain.
