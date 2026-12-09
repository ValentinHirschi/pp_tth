"""Input and output digests of the sector-215 upstream release.

  inputs          check the SHA-256 of every tracked input against fixtures/manifest.json
  collect WORK    print the output digests of a replay (time fields removed from JSON reports)
  verify WORK     authenticate tracked inputs and fixtures, then compare the replay outputs
  pin WORK        (release preparation only) rewrite fixtures/manifest.json from a replay

Fit files are digested on their schema, labels, terms, primes, regulator counts and independent
fields. Only the member named "seconds" records varying timing data in validated outputs.
"""

import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MAN = HERE / "fixtures/manifest.json"

INPUTS = [
    "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz",
    "benchmarks/two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz",
    "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz",
    "benchmarks/two-loop-D0937-uncut-scalar-numerator.json.gz",
    "benchmarks/two-loop-D0496-uncut-scalar-numerator.json.gz",
    "benchmarks/two-loop-D0939-uncut-scalar-numerator.json.gz",
    "reduction/fixtures/two-loop-gg-d0937-complete-native-physical.json.gz",
    "reduction/fixtures/two-loop-gg-d0496-complete-native-physical.json.gz",
    "reduction/fixtures/two-loop-gg-d0937-mask223-physical.json.gz",
    "reduction/fixtures/two-loop-gg-d0496-mask223-physical.json.gz",
    "reduction/fixtures/two-loop-d0409-paper95-archived-recurrence.json.gz",
    "reduction/fixtures/two-loop-gg-d0409-source.json",
    "reduction/fixtures/two-loop-gg-d0496-all-helicity-checks.json",
    "reduction/fixtures/two-loop-gg-s95-all-five-outer-reduction.json.gz",
    "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json",
    "reduction/fixtures/two-loop-gg-sector87-ledger.json",
    "reduction/fixtures/two-loop-gg-sector151-ledger.json",
    "reduction/fixtures/two-loop-gg-sector213-ledger.json",
    "reduction/fixtures/two-loop-gg-light-box-born.json",
    # every reduction/cluster module imported (transitively) by the release scripts
    "reduction/cluster/build_massless_four_line.py",
    "reduction/cluster/dotted_null_pair_scalars.py",
    "reduction/cluster/evaluate_massless_five_line.py",
    "reduction/cluster/evaluate_massless_four_line.py",
    "reduction/cluster/evaluate_shared_five_masters.py",
    "reduction/cluster/evaluate_three_line_sunsets.py",
    "reduction/cluster/four_line_moments.py",
    "reduction/cluster/light_box_born.py",
    "reduction/cluster/light_box_direct.py",
    "reduction/cluster/massless_triangle_daughters.py",
    "reduction/cluster/native_fit_sensitivity.py",
    "reduction/cluster/null_pair_four_line.py",
    "reduction/cluster/on_shell_four_line.py",
    "reduction/cluster/project_bubble_tensors.py",
    "reduction/cluster/project_d0409_reversed_pair.py",
    "reduction/cluster/project_light_box_helicities.py",
    "reduction/cluster/project_light_box_pair.py",
    "reduction/cluster/reduce_five_line_triangles.py",
    "reduction/cluster/reduce_shared_triangle_chain.py",
    "reduction/cluster/replay_d0409_deep.py",
    "reduction/cluster/replay_d0409_lower.py",
    "reduction/cluster/replay_d0409_sector215.py",
    "reduction/cluster/sector126_allspin.py",
    "reduction/cluster/sector126_family.py",
    "reduction/cluster/sector126_ibp.py",
    "reduction/cluster/sector126_map.py",
    "reduction/cluster/sector126_physical.py",
    "reduction/cluster/sector126_pinned.py",
    "reduction/cluster/sector126_rows.py",
    "reduction/cluster/shared_nonplanar_requests.py",
    "reduction/cluster/shared_triangle_chain.py",
    "reduction/cluster/sunset_integrals.py",
    "reduction/cluster/three_line_sunsets.py",
    "reduction/cluster/verify_d0409_scaleless.py",
    "reduction/cluster/verify_massless_four_published.py",
    "reduction/cluster/verify_shared_triangle_chain.py",
    "reduction/cluster/verify_three_line_sunsets.py",
    "reduction/examples/sector215_outer.rs",
    "reduction/examples/d0409_e10_bubble.rs",
    "reduction/examples/d0409_e12/s95_promotion.rs",
    "reduction/examples/d0409_deep.rs",
    "reduction/examples/d0409_lower/deep_fit.rs",
    "reduction/examples/d0409_lower/deep_plan.rs",
    "reduction/examples/d0409_s95_input.rs",
    "reduction/examples/two_loop_s95_fibre/fibre.rs",
    "reduction/examples/two_loop_s95_fibre/corners.rs",
    "reduction/examples/two_loop_s95_fibre/control.rs",
    "reduction/examples/two_loop_s95_fibre/expression.rs",
    "reduction/examples/two_loop_s95_fibre/outer.rs",
    "reduction/examples/d0409_bubble/algebra.rs",
    "reduction/examples/d0409_bubble/feynman.rs",
    "reduction/examples/d0409_bubble/project.rs",
    "reduction/examples/d0409_outer_weights/poly.rs",
    "reduction/examples/d0409_e12/weight.rs",
    "reduction/examples/d0409_e12/regulator.rs",
    "reduction/examples/d0409_e12/sparse.rs",
    "reduction/src/d0409/reference.rs",
    "reduction/Cargo.toml",
    "reduction/Cargo.lock",
    "reduction/sector215_upstream/fixtures/plan.json",
    "reduction/sector215_upstream/weights.py",
    "reduction/sector215_upstream/pipeline.py",
    "reduction/sector215_upstream/replay.py",
    "reduction/sector215_upstream/replay.sh",
    "reduction/sector215_upstream/checks.py",
    "reduction/sector215_upstream/review_fields.py",
    "reduction/sector215_upstream/manifest.py",
    "reduction/sector215_upstream/provenance.py",
    "reduction/sector215_upstream/METHOD.md",
    "reduction/sector215_born/archive.py",
    "reduction/sector215_born/support.py",
    "reduction/sector247_feed/triangle-plans.json.gz",
    "reduction/sector247_feed/daughter215-weights.json.gz",
    "reduction/sector254_feed/native-words.json.xz",
    "reduction/sector215_born/inputs.json",
    "reduction/sector215_born/replay.py",
    "reduction/sector215_born/born.json",
]
REPORTS = ["weights-receipt.json", "outer-labels.json", "check-outer.json", "check-anchor.json", "check-fresh.json",
           "check-support.json", "check-negative.json", "check-downstream.json", "check-handoff.json", "check-planner.json", "check-zero-support.json", "provenance.json"]


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def strip(v):
    if isinstance(v, dict):
        return {k: strip(x) for k, x in v.items() if k != "seconds"}
    if isinstance(v, list):
        return [strip(x) for x in v]
    return v


def json_digest(path):
    return sha_bytes(json.dumps(strip(json.loads(Path(path).read_text())), sort_keys=True).encode())


def collect(work):
    work = Path(work)
    out = {"weights_export": {p.name: sha_bytes(p.read_bytes()) for p in sorted(work.glob("weights-n_l*.json"))},
           "merged": {p.name: sha_bytes(p.read_bytes()) for p in sorted((work / "merged").glob("*.json"))},
           "dots": {p.name: sha_bytes(p.read_bytes()) for p in sorted((work / "dots").glob("*.json"))},
           "fits": {p.name: json_digest(p) for p in sorted((work / "fits").glob("*-fit.json"))},
           "plan_used_content": json_digest(work / "plan/plan.json"),
           "handoff_logical": sha_bytes(gzip.decompress((work / "coefficients.json.gz").read_bytes())),
           "reports": {r: json_digest(work / r) for r in REPORTS if (work / r).exists()}}
    return out


def inputs():
    pinned = json.loads(MAN.read_text())["inputs_sha256"]
    have = {p: sha_bytes((ROOT / p).read_bytes()) for p in INPUTS}
    bad = [p for p in INPUTS if pinned.get(p) != have[p]] + [p for p in pinned if p not in have]
    if bad:
        raise SystemExit(f"tracked inputs differ from the release manifest: {bad}")
    fixture_hashes = json.loads(MAN.read_text())["fixtures_sha256"]
    for name, expected in fixture_hashes.items():
        if sha_bytes((HERE / "fixtures" / name).read_bytes()) != expected:
            raise SystemExit(f"Fixture digest differs: {name}")
    print(f"{len(have)} tracked inputs and {len(fixture_hashes)} release fixtures verified")


def verify(work):
    inputs()
    pinned = json.loads(MAN.read_text())["outputs_sha256"]
    have = collect(work)
    bad = []
    if have.keys() != pinned.keys():
        raise SystemExit("Replay output categories differ from manifest")
    for k, v in pinned.items():
        if isinstance(v, dict):
            bad += [f"{k}/{n}" for n in v.keys() | have.get(k, {}).keys() if v.get(n) != have.get(k, {}).get(n)]
        elif have.get(k) != v:
            bad.append(k)
    if bad:
        raise SystemExit(f"replay outputs differ from the release manifest: {bad}")
    print("all replay outputs equal the release manifest:", {k: (len(v) if isinstance(v, dict) else 1) for k, v in have.items()})


def pin(work):
    doc = json.loads(MAN.read_text()) if MAN.exists() else {}
    doc["schema"] = "pp-tth.sector215-upstream-manifest.v2"
    doc["replay"] = "bash reduction/sector215_upstream/replay.sh OUTDIR [tracked|fresh] [JOBS]"
    doc["inputs_sha256"] = {p: sha_bytes((ROOT / p).read_bytes()) for p in INPUTS}
    doc["outputs_sha256"] = collect(work)
    doc["fixtures_sha256"] = {p.name: sha_bytes(p.read_bytes()) for p in sorted((HERE / "fixtures").iterdir())
                              if p.name not in ("manifest.json",)}
    MAN.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print("pinned", MAN)


if __name__ == "__main__":
    stage, *args = sys.argv[1:]
    {"inputs": inputs, "collect": lambda w: print(json.dumps(collect(w), indent=1)), "verify": verify, "pin": pin}[stage](*args)
