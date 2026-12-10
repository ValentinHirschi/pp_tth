# Independent review record of GG-NL1-MASSLESS72

The reviewer was **Claude Opus 5.5, with a fresh context, on a separate account, giving a single-model review that acted as the release gate.** The verdict was **release after the listed fixes**. The package README's gate table records how each fix was made.

## Files

The four files in this directory are the reviewer's own documents. They are copied byte for byte, except for the redactions listed below.

| file | content | sha256 of the original | sha256 as shipped |
|---|---|---|---|
| `ACCEPTANCE.md` | criteria registered before any producer value was opened | `b7fd98a8808fc5f0ae2aca5315ab6a67c03d6b7515b9ae79bdc288f3f9f70da0` | identical |
| `ACCEPTANCE-addendum.md` | extension to all 66 non-zero graphs, registered before unblinding | `3dad60b276fe033346931d8dbed21fecda3b4e598f4e18b68e1783c9b723de50` | identical |
| `REVIEW.md` | the review | `945c0cb613a40b91802aade36b486860bad56be0da065e795cfbb3b4f47463cf` | `a58e537d79626ff493b4d9e44ddb46ac27a7959998eb9e840a935a37bae171fb` |
| `incidents.md` | the reviewer's process incident notes (originally `logs/incidents.md`) | `9ea144d73773c46f395f49b3e3ce9da417a1363311f8372a73cbbfc16507dffd` | `9f1e02cde5514d49eaa6812316edb831ad11cf43f60ee56109ae996248cad439` |

- The private review milestone that summarises the review has sha256 `a220428ffc185649d6405e6ecbc6589101aa3aabfb7aec47d12352fa0fff783e`.
- The private producer handoff it reviewed has sha256 `ae4f72844fe10dd25a32b9d3b4b498247b90460bc07ff42ab60b40675a5c9a5c`.

## Redactions

The redactions were made for privacy only. No other character was changed.

- **Process ids:** three in total, two in `REVIEW.md` and one in `incidents.md`. Each is replaced by `PID [redacted]`.
- **Batch job identifiers:** one occurrence, naming two reduction pilot jobs in `REVIEW.md` item 8. It is replaced by `[job identifiers redacted]`.

## Not shipped

The review documents also mention some of the reviewer's files that are not shipped here.

- **Source, outputs and logs:** `src/`, `out/`, `logs/` other than the incident notes, and the hash lists.
- **Where the review's numbers enter the package:** the per-graph agreement in `../fixtures/review-agreement.json`, taken from `out/compare_all.json`, sha256 `2559bdd5e9b80737854e766cc582d3227ab4cda03230077c6beedb1aee108909`.
- **Cross-reference to the T1 plan:** `REVIEW.md` item 8 refers to the private T1 family grouped-reduction plan milestone. Its content relevant here, 20 of the 72 ids listed as closed reduction pilots without values, is quoted in the package README.
