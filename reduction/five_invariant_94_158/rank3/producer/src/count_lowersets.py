"""Count per-entry lower-set sizes WITHOUT materialising them (feasibility estimate for words not reconstructed).
Per word: max over entries (lower bound of the word's union) and sum over entries (upper bound).
usage: python -B count_lowersets.py DEGDIR OUT.json"""
import json, sys
from pathlib import Path
import numpy as np

def tri_table(b13, b23, bs, maxsum):
    # T[r] = #{(ks,k13,k23): ks<=bs, k13<=b13, k23<=b23, ks+k13+k23<=r}
    c = np.zeros(bs + b13 + b23 + 1, dtype=np.int64)
    for ks in range(bs + 1):
        for k13 in range(b13 + 1):
            c[ks + k13: ks + k13 + b23 + 1] += 1
    T = np.cumsum(c)
    return lambda r: 0 if r < 0 else int(T[min(r, len(T) - 1)])

def count_entry(dg, ax):
    e, a1, a2, a3 = dg["eps"], dg["a1"], dg["a2"], dg["a3"]
    if min(dg.values()) < 0:
        return 0
    rv = ax[4:]
    T = tri_table(dg[rv[1]], dg[rv[2]], dg[rv[0]], dg["rat"])
    n = 0
    for ke in range(e + 1):
        for i in range(a1 + 1):
            for j in range(a2 + 1):
                for k in range(a3 + 1):
                    at = i + j + k
                    if at > dg["a"]:
                        continue
                    r = min(dg["rat"], dg["kin"] - at, dg["joint1"] - ke - at)
                    n += T(r)
    return n

out = {}
for f in sorted(Path(sys.argv[1]).glob("*.json")):
    d = json.loads(f.read_text())
    ax = ["eps", "a1", "a2", "a3"] + [k for k in ("s", "t13", "t23", "t14", "t24") if k in d["entries"][0]["degrees_adapted"]]
    c = [count_entry(x["degrees_adapted"], ax) for x in d["entries"]]
    out[d["wid"]] = {"max_entry": max(c), "sum_entries": sum(c), "entries": len(c), "max_degrees": d["max_degrees_adapted"]}
Path(sys.argv[2]).write_text(json.dumps(out, indent=0))
mx = max(v["max_entry"] for v in out.values())
print(json.dumps({"words": len(out), "max_word_lower_bound": mx, "sum_over_words_of_max_entry": sum(v["max_entry"] for v in out.values()),
                  "sum_over_words_of_sum_entries": sum(v["sum_entries"] for v in out.values())}))
