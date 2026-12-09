"""Compare a run_se_exact output with the frozen producer production JSON (binary64 floats), per graph x helicity x
measure x order (complex), per graph totals and subsets.  Usage: compare_original.py NEW.json ORIGINAL.json"""
import json, sys
from fractions import Fraction as F
new, old = (json.load(open(p)) for p in sys.argv[1:3])
worst = (0, None)
worst_rel = (0, None)
n = 0
for nm, g in new["graphs"].items():
    go = old["graphs"][nm]
    for tag in ("raw", "exp"):
        for ih in range(16):
            for k in ("-2", "-1", "0", "1"):
                a = [F(x) for x in g[tag + "_helicity"][ih][k]]
                b = [F(x) for x in go["helicity_" + tag][ih]["complex"][k]]
                d = max(abs(a[0] - b[0]), abs(a[1] - b[1]))
                sc = max(abs(a[0]), abs(a[1]))
                n += 1
                if d > worst[0]:
                    worst = (d, (nm, tag, ih, k))
                if sc and d / sc > worst_rel[0]:
                    worst_rel = (d / sc, (nm, tag, ih, k))
sub = {}
for s, r in new["subsets"].items():
    for tag in ("raw", "exp"):
        for k in ("-1", "0", "1"):
            a = 2 * F(r[tag][k][0])
            b = F(old["subsets"][s][tag]["two_re_20digits"][k])
            sub[f"{s}|{tag}|{k}"] = float(abs(a - b) / abs(b)) if b else float(abs(a - b))
print(json.dumps({"entries": n, "max_abs_helicity_diff": float(worst[0]), "at": worst[1], "max_rel_helicity_diff": float(worst_rel[0]),
                  "at_rel": worst_rel[1], "max_rel_subset_two_re_vs_20digits": max(sub.values()), "subset": sub}, indent=0))
