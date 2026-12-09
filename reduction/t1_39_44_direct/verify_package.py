"""One-command verification of reduction/t1_39_44_direct (stdlib only, ~1 s).

  1. byte pins: inherited copies and public inputs equal the SHA-256 in provenance.json;
  2. check.py (inherited checker and rule) re-run: passes and reproduces receipts/compare.json;
  3. routing.py re-run: passes and equals receipts/routing.json;
  4. cross_check.py re-run: passes and equals receipts/cross_check.json;
  5. revised_check.py (release acceptance, converged error model) re-run: passes and equals its receipt;
  6. results.json byte-identical to summarize.py rebuild.

Usage: python -B verify_package.py     (exit 0 = pass)
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import check  # noqa: E402
import cross_check  # noqa: E402
import revised_check  # noqa: E402
import routing  # noqa: E402
import summarize  # noqa: E402


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    fails = []
    prov = json.loads((HERE / "provenance.json").read_bytes())
    n = 0
    for f, d in prov["inherited"]["copied_byte_identical"].items():
        n += 1
        if sha(HERE / f) != d:
            fails.append(f"inherited copy {f} changed")
    for f, d in prov["public_inputs_sha256"].items():
        n += 1
        if sha(ROOT / f) != d:
            fails.append(f"public input {f} changed")
    present = sorted(str(f.relative_to(HERE)) for f in HERE.rglob("*") if f.is_file() and "__pycache__" not in f.parts)
    optional = {"clean-replay.json"}  # added by the release commit after the clean replay of the science commit
    if not (set(prov["release_files"]) - optional <= set(present) <= set(prov["release_files"])) or any("sector118" in f for f in present):
        fails.append(f"package file set differs from provenance release_files: extra {sorted(set(present) - set(prov['release_files']))}, missing {sorted(set(prov['release_files']) - set(present))}")
    print(f"1. byte pins: {n} files checked; package file set within release_files ({len(present)} of {len(prov['release_files'])} files)")

    for f, d in prov["inherited"]["modified_for_release"].items():
        n += 1
        if f != "receipts/compare.json" and sha(HERE / f) != d["sha256"]:
            fails.append(f"release-modified file {f} changed")
    for f, d in prov["review"]["files"].items():
        n += 1
        if sha(HERE / f) != d:
            fails.append(f"review file {f} changed")
    print(f"   + release-modified and review files: {n} pins in total")

    rep = json.loads(json.dumps(check.run(check.DEFAULT_DIRECT, None, None)))
    ref = json.loads((HERE / "receipts/compare.json").read_bytes())
    # receipts/compare.json was written with the pins validated against the full (git-ignored)
    # ancillary files; without them the validation block reads "not available", so it is compared apart.
    pv, rv = ref["published_pins"].pop("validation"), rep["published_pins"].pop("validation")
    if rep != ref:
        fails.append("check.py output differs from receipts/compare.json")
    if pv["ok"] is not True or rv["ok"] is False:
        fails.append("published pins invalid")
    if rep["direct_receipt"]["sha256"] != prov["inherited"]["frozen_direct_receipt"]["sha256"]:
        fails.append("direct receipt not the frozen one")
    if not rep["passed"]:
        fails.extend(f"check.py: {x}" for x in rep["failures"])
    print(f"2. check.py: passed={rep['passed']}, {len(rep['rows'])} row entries, {len(rep['native'])} native, {sum(c['detected'] for c in rep['controls'])}/{len(rep['controls'])} controls; equals compare.json: {rep == ref}")

    r = routing.run()
    same = json.dumps(r, indent=1, sort_keys=True) + "\n" == (HERE / "receipts/routing.json").read_text()
    if not r["passed"] or not same:
        fails.append(f"routing passed={r['passed']} equal={same}")
    print(f"3. routing.py: passed={r['passed']}, equals receipt: {same}")

    c = cross_check.run()
    same = json.dumps(c, indent=1, sort_keys=True) + "\n" == (HERE / "receipts/cross_check.json").read_text()
    if not c["passed"] or not same:
        fails.append(f"cross_check passed={c['passed']} equal={same}")
    print(f"4. cross_check.py: passed={c['passed']}, equals receipt: {same}")

    v = revised_check.run()
    same = json.dumps(v, indent=1, sort_keys=True) + "\n" == (HERE / "receipts/revised_check.json").read_text()
    if not v["passed"] or not same:
        fails.append(f"revised_check passed={v['passed']} equal={same}")
    print(f"5. revised_check.py (release acceptance): passed={v['passed']}, controls {v['controls_detected']}, equals receipt: {same}")

    same = json.dumps(summarize.build(), indent=1, sort_keys=True) + "\n" == (HERE / "results.json").read_text()
    if not same:
        fails.append("results.json differs from rebuild")
    print(f"6. results.json byte-identical to rebuild: {same}")
    if fails:
        print("FAILURES:", *fails, sep="\n  ")
        sys.exit(1)
    print("verify_package: PASS")


if __name__ == "__main__":
    main()
