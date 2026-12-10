# Independent review record of GG-NL0-PGFACT95, first stage

The reviewer was **Claude Opus 5.5, with a fresh context, on a separate account, giving a single-model review that acted as the release gate.** It wrote its own code: a census classifier, the D-dimensional gluon, ghost and quark bubbles, an exact computation of the 20 graphs without a top loop, and its own top-side engine with Feynman-parameter quadrature. The verdict was **release after the listed fixes**. The package README records how each fix was made.

## Files

The three files in this directory are the reviewer's own documents. They are copied byte for byte; nothing was redacted.

| file | content | sha256 (original = shipped) |
|---|---|---|
| `ACCEPTANCE-CRITERIA.md` | criteria written before any producer value was opened | `4a73a7cd13b8c96515874435d2c4b3de50c4fb7a7b3805e607a40b6939068504` |
| `DEVIATIONS.md` | the reviewer's deviations from its own criteria, each dated and recorded as it arose | `888db085f421371ed2ae0368547a4a25e06b8b7b209bc9a66e2e9954368adbb9` |
| `REVIEW.md` | the review | `14d71f31e58a45dccdf10188c5852d233c4bfa2b5b230c08dd470befffd11273` |

- The private review milestone that summarises the review has sha256 `099bc8eb0698c8a9faf079aa934a603598f2ca2ee3b4b752fc46e20ac36a139b`.
- The private producer handoff it reviewed has sha256 `1d9c324285d0e3a50d55db299d120d326d500c92c45e253c8c1ca1bdde0d9c89`.
- The reviewer's frozen predictions had the sha256 values listed under `source_sha256` in `../fixtures/independent.json.gz`. The fixture is an extract: it converts them to this package's configuration keys and drops the entries of the six withheld graphs.

## The reviewer's disclosures about its own work

Both are in the shipped documents. They are restated here so that they are not missed.

1. **Four mislabelled ids in the frozen sample** (`REVIEW.md` U6, `DEVIATIONS.md` first entry). The C4b sample, frozen before computing, labelled D0697, D0313 and D1806 as triangle currents; they are soft abelian boxes. It also labelled D0251 and D0523 as self-energy currents; they are non-abelian triangles. The reviewer recorded this before computing any C4b value. It then widened the sample to all 33 non-soft bubble × current graphs.
2. **One refinement after unblinding** (`REVIEW.md` U7, `DEVIATIONS.md` second entry). At 1 TeV the reviewer's own convergence estimate for the two box currents (nggg-H-nggg, ngggg-H-ngggg) was 10 to 40 times larger than its difference from the producer. Those 22 comparisons were inconclusive at the frozen precision. The reviewer recomputed these two currents at N = 120/160 after seeing the producer values, and all 22 then agreed. That refinement is not blind. It covers five graphs: D0248, D0519, D0945, D0897, D3494.

## Notes by the release steward

- **Top mass at the 1 TeV event.** `REVIEW.md` gives the masses of both events as "m_t 173.3, m_H 125". The public fixture of the 1 TeV point (`benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json`, `authors1TeV`) has m_t = 3078632557772803/2⁴⁴ ≈ 175 GeV and m_H ≈ 125 GeV. Producer and reviewer both read that fixture, so their values refer to m_t = 175 GeV there. `verify.py` checks the mass shells; the README states the masses per event.
- **The six withheld graphs.** `REVIEW.md` quotes the size of the producer's internal allowances and refinement shifts for the six soft-box graphs. This package ships no value and no uncertainty for them.
- **Not shipped:** the reviewer's source code (`src/`), its comparison outputs, logs and hash lists. Its numbers enter the package as the per-graph values in `../fixtures/independent.json.gz`. They are compared there with the producer's values, and `verify.py` re-derives the review's counts from them (for example 17 of 208).
