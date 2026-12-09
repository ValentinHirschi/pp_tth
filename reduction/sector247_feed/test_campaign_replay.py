"""Exercise the complete historical driver with tiny stand-ins for the native solvers."""

import hashlib
import json
import os
import pickle
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGES = {
    "weights247": [2],
    "witness247": [1],
    "plan247": [3],
    "stability247": [2],
    "daughters247": [2],
    "check_ibp247": [2],
    "degree247": [3],
    "nf247": [5],
    "checks_nf": [4],
    "fixture247": [],
    "export215": [4],
    "summary247": [2],
    "outer_routeB": [3],
    "compare_top": [3],
    "cprime247": [2],
    "controls247": [3],
}
MARKER = {"fresh": True}
PLAN = dict.fromkeys(
    ("chart", "targets", "rows", "expect", "words", "first", "support"), 1
)
FULL_OUTPUTS = [
    "weights247",
    "witness247",
    "plan247",
    "plan247-alt",
    "plan247-k",
    "plan247-kalt",
    "stability247",
    "daughters247",
    "check_ibp247",
    "k/check_ibp247",
    "k/checks_nf",
    "k/controls",
    "k/ordering-holdout",
    "k/outer-routeB",
    "k/top-control",
    "k/top-flip-D5-n_l1",
    "k/top-flip-C2-n_l1",
    "cprime/weights",
    "k/summary",
    "kalt/summary",
    "k/degree247",
    "kalt/degree247",
    "k/nf247",
    "kalt/nf247",
    "cprime/nf247",
]
# Inputs resolved implicitly from __file__, as in cprime247.py, and every explicit
# regenerated path must live in NEW_WORK. Marker files keep the solvers out of this test.
MOCK = """
import json, os, pickle, sys
from pathlib import Path
args = sys.argv
stage = Path(args[0]).stem
work = Path(os.environ["EXPECTED_FRESH"])
here = Path.cwd()
assert here == work, (here, work)
def check(path):
    assert path.resolve().is_relative_to(work), path
    assert path.exists(), path
def payload(n):
    p = Path(args[n])
    p.write_text(json.dumps(MARKER))
for n in STAGES.get(stage, []):
    payload(n)
if stage not in ("native_checks","top7879"):
    assert Path(args[0]).resolve().parent == work
for n in {"plan247":(1,), "stability247":(1,), "daughters247":(1,), "check_ibp247":(1,),
          "degree247":(1,2), "nf247":(1,2,3), "checks_nf":(1,2,3), "fixture247":(1,),
          "export215":(1,2), "summary247":(1,), "outer_routeB":(1,2), "compare_top":(1,2),
          "controls247":(1,2), "native_checks":(1,)}.get(stage, ()):
    check(Path(args[n]))
if stage in ("weights247","cprime247"):
    Path(args[1]).write_bytes(b"fresh")
if stage == "cprime247":
    check(Path(args[0]).resolve().parent/"weights247.pkl")
if stage == "plan247": Path(args[2]).write_bytes(pickle.dumps(PLAN))
if stage == "nf247": Path(args[4]).write_bytes(pickle.dumps(MARKER))
if stage == "fixture247": Path(args[2]).write_bytes(b"fixture")
if stage == "native_checks":
    check(Path(os.environ["S95_DATA"])/"weights215.pkl")
    Path(args[2]).write_text(json.dumps(NATIVE))
if stage == "top7879":
    if args[1]=="--d0409-control":
        if os.environ.get("TOP_FLIP"): raise SystemExit(1)
        print(json.dumps(MARKER))
    else:
        check(Path(args[1])); payload(2)
if stage == "stub_feed":
    base=Path(args[1])
    check(base)
    if args[2]=="outer":
        for tag in os.environ.get("FLAVOURS","n_l1 n_l0").split():
            check(base/("weights-"+tag+".json"))
    else:
        check(base.parent/"nf247.pkl")
    if ("merge" in args or args[2]=="outer"):
        (base/"merged").mkdir(exist_ok=True)
        (base/"merged/n_l1-total-16.json").touch()
    if "fits" in args:
        res=base/"results"; res.mkdir(exist_ok=True)
        for suffix in ("-value.json","-top.json"):
            (res/("test"+suffix)).write_text(json.dumps(MARKER))
        (res/"test-fit.json").write_text(json.dumps({"terms":[],"primes":[97]}))
        (res/"assembled.json").write_text(json.dumps(MARKER))
"""
NATIVE = {
    "A_native_replay": {
        "A": {
            "passed": True,
            "reversed_equations": False,
            "tail": '"reverse_source_order":false,"matched_full_Rust_probe":true,"verified_exact_regulator_coefficients":34}',
        }
    },
    "C_mutations": {
        "one_e11_source_sign_flipped": {
            "detected": True,
            "message": "ValueError: independent comparison failed for weights_real_imaginary",
        }
    },
}


def snapshot(p):
    return {
        f.relative_to(p): hashlib.sha256(f.read_bytes()).digest()
        for f in p.rglob("*")
        if f.is_file()
    }


class FreshProducerReplay(unittest.TestCase):
    def test_all_stages_read_their_new_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref = root / "repo/checks/native-campaign/mask247-fixture"
            s95 = ref.parent / "s95-mask215-allspin-SnUxZaqX"
            s95.mkdir(parents=True)
            ref.mkdir()
            for n in FULL_OUTPUTS:
                f = ref / (n + ".json")
                f.parent.mkdir(parents=True, exist_ok=True)
                f.write_text(json.dumps(MARKER))
            for n in ("plan247", "plan247-alt", "plan247-k", "plan247-kalt"):
                (ref / (n + ".pkl")).write_bytes(pickle.dumps(PLAN))
            for n in ("k", "kalt", "cprime"):
                (ref / n / "nf247.pkl").write_bytes(pickle.dumps(MARKER))
                res = ref / n / "feed/results"
                res.mkdir(parents=True)
                for m in ("test-value.json", "test-top.json", "assembled.json"):
                    (res / m).write_text(json.dumps(MARKER))
                (res / "test-fit.json").write_text(
                    json.dumps({"terms": [], "primes": [97]})
                )
            (ref / "k/native-checks.json").write_text(json.dumps(NATIVE))
            (ref / "weights247.pkl").write_bytes(b"fresh")
            (ref / "fixtures").mkdir()
            (ref / "fixtures/k-subloop-daughters-routeA.json.gz").write_bytes(
                b"fixture"
            )
            body = (
                f"STAGES={STAGES!r}\nMARKER={MARKER!r}\nPLAN={PLAN!r}\nNATIVE={NATIVE!r}\n"
                + MOCK
            )
            for n in (*STAGES, "stub_feed"):
                (ref / (n + ".py")).write_text(body)
            for n in ("native_checks", "top7879"):
                (s95 / (n + ".py")).write_text(body)
            (ref / "feed215.sh").write_text(
                'exec python3 -B stub_feed.py "$1" feed "${@:4}"'
            )
            (ref / "run_outer.sh").write_text('exec python3 -B stub_feed.py "$1" outer')
            (s95 / "fits.sh").write_text(
                'exec python3 -B stub_feed.py "$S95_DATA" fit fits'
            )
            lap = ref / "lap247/target/release/lap247"
            lap.parent.mkdir(parents=True)
            lap.write_text("fixture")
            lap.chmod(0o700)
            bin_dir = root / "bin"
            bin_dir.mkdir()
            uv = bin_dir / "uv"
            uv.write_text(
                '#!/usr/bin/env bash\nwhile [[ $1 != python ]]; do shift; done\nshift\nexec "$RUN_PYTHON" "$@"\n'
            )
            uv.chmod(0o700)
            work = root / "new"
            fresh = work / "checks/native-campaign" / ref.name
            env = {
                **os.environ,
                "EXPECTED_FRESH": str(fresh),
                "RUN_PYTHON": sys.executable,
                "PATH": str(bin_dir) + os.pathsep + os.environ["PATH"],
            }
            cmd = [
                "bash",
                str(HERE / "campaign_replay.sh"),
                str(ref),
                str(work),
                "full",
            ]
            before = snapshot(ref)
            p = subprocess.run(
                cmd, check=False, env=env, capture_output=True, text=True
            )
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertEqual(snapshot(ref), before)
            self.assertNotEqual(
                subprocess.run(
                    cmd, check=False, env=env, capture_output=True
                ).returncode,
                0,
            )
            self.assertEqual(snapshot(ref), before)
            (ref / "k/nf247.pkl").write_bytes(pickle.dumps({"fresh": False}))
            cmd[-2] = str(root / "mismatch")
            env["EXPECTED_FRESH"] = str(
                root / "mismatch/checks/native-campaign" / ref.name
            )
            p = subprocess.run(
                cmd, check=False, env=env, capture_output=True, text=True
            )
            self.assertNotEqual(p.returncode, 0)
            self.assertIn("k/nf247.pkl", p.stderr)


if __name__ == "__main__":
    unittest.main()
