"""Compare MadLoop one-loop partner pieces with the analytic factors F(eps) (raw, mu^2 = 1):
MadLoop_h(mode2/mode3, eps^k) / Born_h  ==  2Re / 2Im [ (F(eps) Gamma(1-eps))_k ]   for every helicity h.
  python -B compare_madloop.py fixtures/madloop-partners.json OUT.json"""
import json, sys
from pathlib import Path
import mpmath as mp
sys.path.insert(0, str(Path(__file__).resolve().parent))
import analytic as A

def main(mlp, outp):
    mp.mp.dps = 40
    ml = json.loads(Path(mlp).read_text())
    ev = A.load_events()
    res = {}
    for filt, keys in (("vertex", ("F_A", "F_NA")), ("selfen", ("pi_gl", "pi_gh"))):
        for name, e in ev.items():
            b0, b1, s = A.born_overlaps(e)
            F = A.factors(mp.mpf(s), mp.mpf(1))
            ser = A.laurent(lambda z: sum(F[k](z) for k in keys) * mp.gamma(1 - z), -2, 0)
            rows = {k.split("|")[1]: v for k, v in ml["filters"][filt]["rows"].items() if k.split("|")[0] == name}
            worst = {}
            for h, r in rows.items():
                born = r["mode2"][0]
                assert abs(r["mode3"][0] - born) <= 1e-12 * born
                for i, o in enumerate((-2, -1, 0), 1):
                    for mode, part in (("mode2", mp.re), ("mode3", mp.im)):
                        exp = float(2 * part(ser[o])) * born
                        got = r[mode][i]
                        key = f"{'2Re' if mode == 'mode2' else '2Im'}_eps{o}"
                        w = worst.setdefault(key, {"max_rel_helicity": 0.0, "max_abs_over_born_helicity": 0.0,
                                                   "max_abs_zero_born_helicity": 0.0, "analytic_zero": True})
                        if born == 0:
                            w["max_abs_zero_born_helicity"] = max(w["max_abs_zero_born_helicity"], abs(got))
                            continue
                        w["max_abs_over_born_helicity"] = max(w["max_abs_over_born_helicity"], abs(got - exp) / born)
                        if abs(exp) > 1e-12 * born:
                            w["analytic_zero"] = False
                            w["max_rel_helicity"] = max(w["max_rel_helicity"], abs(got - exp) / abs(exp))
                        if h == "sum":
                            w.update(sum_madloop=got, sum_analytic=exp, sum_abs_diff=abs(got - exp))
            res[f"{filt}|{name}"] = {"born_sum_madloop": rows["sum"]["mode2"][0], "born_sum_analytic": (b0 + b1).real,
                                     "born_rel_diff": abs(rows["sum"]["mode2"][0] - (b0 + b1).real) / (b0 + b1).real,
                                     "helicities": len(rows) - 1, "zero_born_helicities": sum(1 for h, r in rows.items() if r["mode2"][0] == 0), "orders": worst}
    Path(outp).write_text(json.dumps(res, indent=1) + "\n")
    for k, v in res.items():
        print(k, "born rel %.1e" % v["born_rel_diff"], {o: ("abs/born %.1e" % w["max_abs_over_born_helicity"]) if w["analytic_zero"] else ("rel %.1e" % w["max_rel_helicity"]) for o, w in v["orders"].items()})

if __name__ == "__main__":
    main(*sys.argv[1:3])
