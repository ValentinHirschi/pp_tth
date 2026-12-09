"""Pack fresh evaluate28/light_reconstruction outputs into release fixtures, then derive results.json.

Usage: python -B generate.py --runs DIR
DIR holds evid-KEY.json (evaluate28 --evidence), chart-KEY.json (--control coordinates), top-KEY.json
(--control ref_top), sibling-KEY.json (light_reconstruction), control-NAME.json, massless-500.json and the
matching *.time files written by GNU time -f "%e wall %U user %S system".
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import budget
from census import select

KINDS = ("evid", "chart", "top")


def stored(row):
    return [row["complex"][str(k)] for k in budget.STORED]


def graphs(out, full=False):
    hel = list(next(iter(out["subsets"].values()))["helicity_raw"])
    if hel != budget.HELICITIES:
        raise ValueError("helicity label order")
    rows = {}
    for name, g in out["graphs"].items():
        rows[name] = {"raw": stored(g["raw"]), "exp": stored(g["exp"]),
                      "helicities": dict(zip(budget.HELICITIES, (stored(h) for h in g["helicity_raw"]), strict=True))}
        if full:
            rows[name].update({k: g[k] for k in ("id", "subset", "closed_top", "scaleless")})
            rows[name]["raw_2Re_20digits"] = [g["raw"]["two_re_20digits"][str(k)] for k in range(-5, 1)]
            rows[name]["exp_2Re_20digits"] = [g["exp"]["two_re_20digits"][str(k)] for k in range(-5, 1)]
    return rows


def timing(runs, name):
    path = runs / f"{name}.time"
    if not path.exists():
        return None
    words = path.read_text().split()
    return {"process_wall_s": float(words[0]), "user_cpu_s": float(words[2]), "system_cpu_s": float(words[4])}


def pack(path, data):
    path.write_bytes(gzip.compress((json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n").encode(), mtime=0))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", type=Path, required=True)
    a = ap.parse_args()
    runs = a.runs
    sel = select()
    costs = {"schema": "gg-single-heavy-gluon-ghost-28-costs-v1",
             "scope": ("One process per run on the shared itphlies host with OPENBLAS/OMP threads = 1. Process wall and "
                       "CPU come from GNU time and include interpreter start, imports, JSON output and, for evidence "
                       "runs, the independent float simplex and the 34-digit contour/step variations. Internal "
                       "timers start after loading the symbolic kernels."),
             "symbolic_build": timing(runs, "build"), "events": {}}
    for key, point in budget.EVENTS.items():
        raw = {k: json.loads((runs / f"{k}-{key}.json").read_text()) for k in KINDS}
        native = raw["evid"]
        for k in KINDS:
            if (raw[k]["point"], raw[k]["mu2"], raw[k]["mt"], raw[k]["s"]) != (native["point"], native["mu2"], native["mt"], native["s"]):
                raise ValueError(f"{k} run is not the same event as the evidence run at {key}")
        event = {"key": key, "point": point, "s": native["s"], "mt": native["mt"], "mu2": native["mu2"],
                 "born_sum_GeV_minus2": native["born_sum_GeV_minus2"], "born_by_helicity": native["born_by_helicity"],
                 "native": {"graphs": graphs(native, True),
                            "subsets": {s: {"raw": stored(v["raw"]), "exp": stored(v["exp"]), "merged": v["merged"]}
                                        for s, v in native["subsets"].items()}},
                 "chart": {"graphs": graphs(raw["chart"])}, "top": {"graphs": graphs(raw["top"])},
                 "direct": {s: {t: {k: v[k] for k in ("two_re", "two_im", "quadrature_abs_2Re", "quadrature_abs_2Im",
                                                      "roundoff_allowance")} for t, v in native["direct"][s].items()}
                            for s in budget.GROUPS},
                 "production_quadrature": native["production_quadrature"]}
        sib = runs / f"sibling-{key}.json"
        if sib.exists():
            s = json.loads(sib.read_text())
            event["sibling"] = {k: s[k] for k in ("heavy_from_light", "undoubled_helicity_raw", "triangle_ratio",
                                                  "closed_vertex_ratio", "bubble_ratio")}
        pack(budget.FIX / f"event-{key}.json.gz", event)
        costs["events"][key] = {"evaluate_internal": native["timing"],
                                **{k: timing(runs, f"{k}-{key}") for k in KINDS},
                                "light_sibling": timing(runs, f"sibling-{key}")}
    base = json.loads((runs / "evid-500.json").read_text())
    control = {"native_union28_raw": stored(base["subsets"]["union28"]["raw"]), "union28_raw": {}}
    for name in ("mass1.01", "conj_all", "conj_massive", "swap_orientation_one", "drop_one", "J_to_q"):
        c = json.loads((runs / f"control-{name}.json").read_text())
        if (c["point"], c["mu2"], c["control"]) != ("archived", base["mu2"], name):
            raise ValueError("control run " + name)
        control["union28_raw"][name] = stored(c["subsets"]["union28"]["raw"])
    massless = json.loads((runs / "massless-500.json").read_text())
    light = json.loads((runs / "sibling-500.json").read_text())["light"]["graphs"]
    by_id = {g["id"]: g for g in light.values()}
    rows = {}
    for g in sel["graphs"]:
        m, l = massless["graphs"][g["name"]], by_id[g["light_id"]]
        rows[g["name"]] = {"raw": stored(m["raw"]), "exp": stored(m["exp"]),
                           "light_raw": stored(l["raw"]), "light_exp": stored(l["exp"])}
    control["massless_vs_light"] = {"point": "archived", "graphs": rows}
    pack(budget.FIX / "controls.json.gz", control)
    (HERE / "costs.json").write_text(json.dumps(costs, indent=1) + "\n")
    print("packed", len(budget.EVENTS), "events")


if __name__ == "__main__":
    main()
