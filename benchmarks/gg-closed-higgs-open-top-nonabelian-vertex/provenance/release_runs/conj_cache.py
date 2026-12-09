"""Wrong-sheet (+i0) mutation input: copy an atom cache with every complex-deformed atom series complex-conjugated.

For real kinematics the +i0 continuation of a Feynman-parameter atom is the complex conjugate of the -i0 one (the
producer's reversed-contour control equals the conjugate to 8e-17; the public six-box check shows the same to 5e-16), so
this cache is the closed-top parent evaluated on the wrong causal sheet.  Real (mp-plain) atoms are copied unchanged.

Usage: python -B conj_cache.py --cache-in FILE --out FILE
"""
import argparse
import json
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-in", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cd = json.loads(Path(a.cache_in).read_text())
    n = 0
    for ent in cd["atoms"]:
        if ent["route"] == "complex128-deformed":
            ent["series"] = {o: [v[0], v[1][1:] if v[1].startswith("-") else "-" + v[1]] for o, v in ent["series"].items()}
            n += 1
    cd["mutation"] = {"wrong_sheet_conjugated_complex_atoms": n}
    Path(a.out).write_text(json.dumps(cd))
    print("conjugated", n)


if __name__ == "__main__":
    main()
