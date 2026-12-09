"""Each integration record integrates the integral it is filed under (new in the package; independent of hashes).

  EPS1_1TEV_WORKDIR=W python -B records_check.py  -> W/results/records_check.json, exit 1 on any mismatch

A record could be byte-intact yet filed under the wrong parent (label/key of another master). This check uses
the record's own content:
  * the masses and pair invariants stored in the record canonicalize (defs.canonical) to the key in its label
    (direct and pinch records: the integral itself; d6 records: the parent master, with D0 = 6);
  * D0 = 4 for direct/pinch records, 6 for d6 records; N matches the number of masses;
  * a d6 or pinch record's stored recurrence vector b, B equals the one recomputed from the definitions;
  * the Laurent window is eps^-2..eps^3 (P_HI = 3); the evaluator hash is that of the unchanged public
    physical_box_pentagon/secdec1l.py; the definitions hash is that of the frozen definitions.json; the driver hash
    is that of the eval3.py frozen at launch (no driver edit happened in this campaign: one hash on all records).
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402
import defs  # noqa: E402

sys.path.insert(0, str(paths.SECDEC_DIR))
import secdec1l as sd  # noqa: E402

CAMP = paths.workdir()
EVALUATOR = "02a26f6083e34830b94d42019d682d72268f6a100202cc244bb7b2dabc82697c"
DEFINITIONS = "be2c3cef7ba5937b716587d86a54ec5aea659e657d7e910271674754500293f7"
DRIVER = "37d327864891aaaa6253f0796a6012ce2ae5c436347a546ea6de9c59ff2de2d4"


def main():
    d = json.loads((CAMP / "results/definitions.json").read_text())
    bad, n = [], 0
    for f in sorted((CAMP / "results/raw").glob("*.json")):
        r = json.loads(f.read_text())
        n += 1
        label = f.stem
        key = label.split("-")[0]
        m2 = [Fraction(x) for x in r["masses2"]]
        pairs = {tuple(map(int, k.split(","))): Fraction(v) for k, v in r["pairs"].items()}
        ck = defs.key_hash(defs.canonical(m2, pairs))
        if r["kind"] == "d6":
            ok = ck == r["key"] == key and r["D0"] == 6
        else:
            ok = ck == key and r["D0"] == 4 and r["label"] == label
        ok = ok and r["N"] == len(m2) and r["method"]["P_HI"] == 3 and r["evaluator_sha256"] == EVALUATOR
        ok = ok and r["definitions_sha256"] == DEFINITIONS and r["driver_sha256"] == DRIVER
        if r["kind"] in ("d6", "pinch") and ok:
            u = d["unique"][r["key"]]
            b, B = sd.OneLoop(*defs.geometry(u, d["point"]), r["key"], 4).recurrence_b()
            ok = [str(x) for x in b] == r["b"] and str(B) == r["B"]
        if not ok:
            bad.append(label)
    out = {"records": n, "mismatched": bad}
    (CAMP / "results/records_check.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"{n} records, {len(bad)} mismatched")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
