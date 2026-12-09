"""After freeze: (1) my D6 records vs the frozen engine D6 values, (2) boxes/pentagons rebuilt with the engine D6
(recurrence with my frozen pinches) vs my primary/secondary and vs the authors' AMFlow, at eps^1..eps^3.
  python -B src/engine_compare.py -> results/engine_compare.json"""
import gzip, json, sys
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
SNAP = paths.ROOT
sys.path.insert(0, str(HERE))
import collect as C  # noqa: E402
assert (CAMP / "results/freeze.json").exists()
E = json.loads((CAMP / "results/engine_d6_all.json").read_text())["results"]
M3 = json.loads((CAMP / "results/masters_eps3.json").read_text())
fx = json.loads(gzip.decompress((SNAP / "one_loop_squared/fixtures/squared_masters_gg_1tev.json.gz").read_bytes()))
st = C.Store()
out = {"d6": {}, "rebuilt": {}}
for key, e in E.items():
    n = e["lines"]
    eng = {p: complex(*e["orders"][str(p)]["C"]) for p in range(-1, 5)}
    sprd = {p: e["orders"][str(p)]["spread_BC"] + 0.2 * e["orders"][str(p)]["spread_AB"] for p in range(-1, 5)}
    tags = ["a"] if n == 4 else ["c", "d"]
    rec = {}
    for t in tags:
        r = st.rec(f"{key}-d6-{t}")
        v = C.ser(r)
        rec[t] = {str(p): {"abs_diff": abs(v[p] - eng[p]), "engine_spread": sprd[p], "record_err_sum": r["err_sum"]} for p in range(0, 4)}
    out["d6"][key] = {"lines": n, "gg": e["gg_columns"], "uv_pole": e["uv_pole_max"], "records": rec}
    # rebuilt with engine D6 + my primary pinches (direct a), all orders -2..3
    I = st.geom(key)
    eng_full = {p: (eng[p] if p >= -1 else 0j) for p in range(-2, 4)}
    rb = st.recurrence(I, lambda ck: (st.direct(ck, "a") or (None,))[0], eng_full)
    j = e["gg_columns"][0]
    mine = M3["channels"]["gg"][str(j)]
    amf = {c["power"]: (complex(float(c["re"]), float(c["im"])), float(c["absolute_error"])) for c in fx["master_rows"][j]["coefficients"]}
    row = {}
    for p in range(1, 4):
        prim = complex(*mine["all_orders_primary"][str(p)])
        sec = complex(*mine["all_orders_secondary"][str(p)])
        row[str(p)] = {"rebuilt_minus_primary": abs(rb[p] - prim), "rebuilt_minus_secondary": abs(rb[p] - sec),
                       "sigma_mine": mine["sigma"][str(p)], "over_sigma_mine": abs(rb[p] - prim) / mine["sigma"][str(p)],
                       "rebuilt_minus_amflow": abs(rb[p] - amf[p][0]), "amflow_error": amf[p][1]}
    out["rebuilt"][str(j)] = {"key": key, "lines": n, "orders": row}
summ = {}
for p in ("1", "2", "3"):
    for n in (4, 5):
        rows = [v["orders"][p] for v in out["rebuilt"].values() if v["lines"] == n]
        summ[f"{p}/N{n}"] = {"max_over_sigma_mine": max(r["over_sigma_mine"] for r in rows),
                             "max_rebuilt_minus_amflow_over_amflow_error_where_amflow_sharper":
                                 max((r["rebuilt_minus_amflow"] / r["amflow_error"] for r in rows if r["amflow_error"] < r["sigma_mine"]), default=None)}
dd = {}
for key, v in out["d6"].items():
    for t, r in v["records"].items():
        for p, x in r.items():
            k = f"N{v['lines']}-{t}-e{p}"
            dd[k] = max(dd.get(k, 0), x["abs_diff"])
out["summary"] = {"rebuilt": summ, "max_abs_d6_record_minus_engine": dd,
                  "max_uv_pole": max(v["uv_pole"] for v in out["d6"].values())}
(CAMP / "results/engine_compare.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out["summary"], indent=1))
