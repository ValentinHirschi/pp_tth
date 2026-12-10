"""Per-word Laurent coefficients of native mask-220 words from the literal-basis table.

I_w = sum_R K_wR(eps) g_R(eps)/root_R with K from sector220_physical.load_table.
Order n is emitted only if every used row R satisfies n - v_R <= 4 (canonical
weights 0..4 suffice).  Output follows the black-box producer layout of
checks/native-campaign/five-line-blackbox-di7dcU.

usage: sector220_words.py MANIFEST TABLE OUT.json [--words WORDS.json] [--source s4|s0]
"""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp
from sector220_physical import TRANSPORTS, laurent, load_table, masters, number, roots_at


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("manifest", type=Path)
    ap.add_argument("table", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--words", type=Path)
    ap.add_argument("--source", default="s4")
    ap.add_argument("--point", default="500_GeV", choices=sorted(TRANSPORTS))
    a = ap.parse_args()
    mp.mp.dps = 60
    manifest = json.loads(a.manifest.read_text())
    kernels, norm = load_table(json.loads(a.table.read_text()), manifest)
    transport = json.loads(TRANSPORTS[a.point].read_text())
    if transport["native_event"]["coordinates"] != manifest["chart"]:
        raise ValueError("event mismatch")
    roots = roots_at(manifest["chart"])
    master = masters(transport, list(norm))
    words = [tuple(w) for w in json.loads(a.words.read_text())] if a.words else sorted(kernels)
    out = []
    for w in words:
        if w not in kernels:
            continue
        series = {}
        for r, (num, den) in kernels[w].items():
            low, cs = laurent(num, den, 4)
            series[r] = (low, cs)
        lows = [s[0] for s in series.values() if s[1]]
        first = min(lows)
        last = min(v + 4 for v in lows)
        vals = []
        for n in range(first, last + 1):
            z = mp.mpc(0)
            for r, (low, cs) in series.items():
                root = norm[r][2]
                rv = roots[root][1] if root else 1
                g = master[r][a.source][0]
                for k in range(5):
                    i = n - k - low
                    if 0 <= i < len(cs) and cs[i]:
                        z += number(Q(cs[i])) * g[k] / rv
            vals.append([mp.nstr(z.real, 40), mp.nstr(z.imag, 40)])
        out.append({"word": list(w), "orders": list(range(first, last + 1)), "laurent": vals})
    a.output.write_text(json.dumps({"point": a.point, "source": a.source, "words": out}, indent=1) + "\n")
    print(len(out), "words")


if __name__ == "__main__":
    main()
