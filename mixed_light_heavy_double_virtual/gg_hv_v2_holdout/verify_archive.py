#!/usr/bin/env python3
"""Verify the released package from a clean `git archive`, and that it refuses mutations.

usage: python -B verify_archive.py [--rev REV] [--skip-tests]

Extracts only this package and its pinned upstream files at REV (default
HEAD) into a temporary directory that is removed on exit, then:
  1. the archived file list equals the manifest exactly (no build output,
     logs, bytecode or stray files), every file is text, at most 3 MB, and
     free of operator paths and credential markers;
  2. holdout_check.py --check, manifest.py --check and the unit tests pass
     inside the archive;
  3. a one-byte change to any fixture or source is refused by the manifest,
     and a one-ulp change to a refit eps^2 value or a product number is
     refused by the product comparison even after the manifest is rebuilt.
Standard library and git only.
"""

import argparse
import io
import json
import math
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = HERE.relative_to(ROOT).as_posix()
MAX_BYTES = 3_000_000
# assembled from pieces so this file does not match itself
FORBIDDEN = ["/sha" + "red/", "/ho" + "me/", "/t" + "mp/", "/com" + "mon/", "OtjP" + "1oDM", "vhir" + "schi",
             "itph" + "lies", "Bear" + "er ", "sk-" + "ant", "SYMBOLICA_" + "LICENSE="]


def run(cmd, cwd):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def extract(rev, dest):
    sys.path.insert(0, str(HERE))
    import manifest  # noqa: E402  (this checkout's list of upstream paths)
    paths = [PKG] + list(manifest.UPSTREAM)
    raw = subprocess.check_output(["git", "archive", "--format=tar", rev, "--", *paths], cwd=ROOT)
    with tarfile.open(fileobj=io.BytesIO(raw)) as tar:
        tar.extractall(dest, filter="data")
    return manifest


def scan(pkg, manifest):
    problems = []
    expected = {*manifest.SOURCES, *(f"fixtures/{f}" for f in manifest.FIXTURES), "fixtures/manifest.json"}
    found = {p.relative_to(pkg).as_posix() for p in pkg.rglob("*") if p.is_file()}
    if found != expected:
        problems.append(f"file list differs: extra {sorted(found - expected)}, missing {sorted(expected - found)}")
    for rel in sorted(found):
        data = (pkg / rel).read_bytes()
        if len(data) > MAX_BYTES:
            problems.append(f"{rel} larger than {MAX_BYTES} bytes")
        if b"\0" in data:
            problems.append(f"{rel} is binary")
        text = data.decode("utf-8", errors="replace")
        for f in FORBIDDEN:
            if f in text:
                problems.append(f"{rel} contains {f!r}")
    return problems, sorted(found)


def checks(root, pkg, tests):
    results = {
        "holdout_check": run([sys.executable, "-B", str(pkg / "holdout_check.py"), "--check"], root),
        "manifest": run([sys.executable, "-B", str(pkg / "manifest.py"), "--check"], root),
    }
    if tests:
        results["tests"] = run([sys.executable, "-B", "-m", "unittest", "-q", "test_holdout"], pkg)
    return {k: (r.returncode, (r.stdout + r.stderr).strip().splitlines()[-1:] ) for k, r in results.items()}


def mutate_ulp(path, locate):
    doc = json.loads(path.read_text())
    holder, key = locate(doc)
    holder[key] = math.nextafter(holder[key], math.inf)
    path.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")


def mutation_controls(root, pkg, files):
    out = []
    for rel in files:
        if rel == "fixtures/manifest.json":
            continue
        p = pkg / rel
        orig = p.read_bytes()
        i = len(orig) // 2
        p.write_bytes(orig[:i] + bytes([orig[i] ^ 1]) + orig[i + 1:])
        r = run([sys.executable, "-B", str(pkg / "manifest.py"), "--check"], root)
        out.append({"mutation": f"one byte flipped in {rel}", "refused": r.returncode != 0})
        p.write_bytes(orig)

    def refit(doc):
        v = next(v for v in doc["runs"]["refits"]["variants"] if v["name"] == "dims79_shift_a")
        return v["events"]["archived_500gev"]["graphs"]["D104"]["mu2_1"]["per_helicity_eps2"][0], 0

    def prod(doc):
        return doc["refit_propagation"]["authors_1tev"]["mu_mt"]["summary"], "coherent_complex_max"

    for rel, loc, label in (("fixtures/evidence.json", refit, "one ulp in a refit eps^2 helicity value"),
                            ("fixtures/v2-holdout.json", prod, "one ulp in the 1 TeV coherent shift")):
        p = pkg / rel
        orig = p.read_bytes()
        mutate_ulp(p, loc)
        man = pkg / "fixtures" / "manifest.json"
        morig = man.read_bytes()
        run([sys.executable, "-B", str(pkg / "manifest.py")], root)  # attacker rebuilds the manifest
        r = run([sys.executable, "-B", str(pkg / "holdout_check.py"), "--check"], root)
        out.append({"mutation": label + " (manifest rebuilt)", "refused": r.returncode != 0})
        p.write_bytes(orig)
        man.write_bytes(morig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rev", default="HEAD")
    ap.add_argument("--skip-tests", action="store_true")
    args = ap.parse_args()
    rev = subprocess.check_output(["git", "rev-parse", args.rev], cwd=ROOT, text=True).strip()
    with tempfile.TemporaryDirectory(prefix="gg-hv-v2-archive-") as tmp:
        root = Path(tmp)
        manifest = extract(rev, root)
        pkg = root / PKG
        problems, files = scan(pkg, manifest)
        res = checks(root, pkg, not args.skip_tests)
        muts = mutation_controls(root, pkg, files)
        after = checks(root, pkg, False)
    ok = not problems and all(c == 0 for c, _ in res.values()) and all(m["refused"] for m in muts) \
        and all(c == 0 for c, _ in after.values())
    print(json.dumps({"rev": rev, "files": len(files), "scan_problems": problems,
                      "checks": {k: {"exit": c, "last_line": t} for k, (c, t) in res.items()},
                      "mutations_refused": f"{sum(m['refused'] for m in muts)}/{len(muts)}",
                      "unrefused": [m["mutation"] for m in muts if not m["refused"]],
                      "clean_after_restore": all(c == 0 for c, _ in after.values()),
                      "verdict": "PASS" if ok else "FAIL"}, indent=1))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
