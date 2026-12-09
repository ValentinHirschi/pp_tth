"""costs.json of the package: literal machine timings of every corrected run (context vs evaluation), exact transport,
the producer and reviewer costs as recorded by them, and the verifier/archive replays (filled by the caller)."""
import json, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
ROOT = HERE.parents[3]
PKG = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(PKG))
runs = {}
for l in (CAMP / "logs/timings.jsonl").read_text().splitlines():
    d = json.loads(l)
    p = CAMP / "results" / (d["label"] + ".json")
    rec = {"wall_s": d["wall_s"], "cpu_s": d["cpu_s"], "max_rss_MB": d["max_rss_MB"], "exit": d["exit"], "utc": d["utc"]}
    if p.exists():
        t = json.loads(p.read_text())["timing_seconds"]
        rec["context_s"] = round(t["context_symbolic_parent_build_and_colour"] + t["states_borns"], 3)
        rec["evaluation_s"] = round(t["forms"] + t["atoms_and_expansion"] + t["self_energy"] + t["assembly"], 3)
        rec["breakdown_s"] = {k: round(v, 3) for k, v in t.items()}
    runs[d["label"]] = rec
# exact transport: all 8 x 16 two-loop series of one event to (mu^2 = 1, exp), Decimal
import numerics as N, verify as V
inp = V.load_inputs()
R = inp["runs"]["authors1TeV-mt-exact-closure-n72"]
ser = [V.series_cx(h) for nm in R["graphs"] for h in R["graphs"][nm]["raw_helicity"]]
t0 = time.perf_counter()
m2 = N.dec(R["mt"].split("/")[0]) / N.dec(R["mt"].split("/")[1]) if "/" in R["mt"] else N.dec(R["mt"])
m2 = m2 * m2
t = N.smul(N.exp_series(2 * (N.Dm(1) / m2).ln(), 6), N.exp_series(2 * N.EULER, 6), hi=6)
out = [V.apply_t(t, s) for s in ser]
t_transport = time.perf_counter() - t0
prod = json.loads((ROOT / "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/gg-closed-higgs-92-open-top-current.json").read_text())["cost"]
rev = json.loads((ROOT / "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/gg-closed-higgs-open-top-eight-independent.json").read_text())["isolated_replay_and_cost"]
blind = json.loads((ROOT / "checks/native-campaign/post-maintenance-20261209T0909Z/gg-closed-higgs-open-top-eight-independent-R9vK4mTz/audit_03_blinded_predictions.json").read_text())["elapsed_seconds"]
tot_wall = sum(r["wall_s"] for r in runs.values())
costs = {
    "machine": "itphlies, one single-threaded python process at a time (OMP/OpenBLAS/MKL threads = 1), no cluster",
    "corrected_runs": {"count": len(runs), "total_wall_s": round(tot_wall, 1), "total_cpu_s": round(sum(r["cpu_s"] for r in runs.values()), 1),
                       "max_rss_MB": max(r["max_rss_MB"] for r in runs.values()), "per_run": runs,
                       "note": "context = symbolic parent build, exact colour, states and Borns; evaluation = Born-projected forms, closed-top atoms (n Gauss-Legendre nodes per dimension), self-energy series, assembly. mu^2 = 1 runs are rebuilds kept only as checks of the exact transport."},
    "exact_scale_and_measure_transport": {"what": "128 two-loop series (8 graphs x 16 helicities, one event) to mu^2 = 1 and exp measure, Decimal 60 digits",
                                          "seconds": round(t_transport, 4), "vs_rebuild_s": runs.get("authors1TeV-mu1-exact-closure-n72", {}).get("wall_s")},
    "producer_recorded": prod,
    "reviewer_recorded": {"blind_predictions_elapsed_s": blind, "replays": rev["replays"]},
    "not_recomputed": "no upstream campaign (52 VP, 61, 92 census, producer engine builds) was rerun beyond the Class-A runs listed here",
}
(PKG / "costs.json").write_text(json.dumps(costs, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: v for k, v in costs.items() if k != "corrected_runs"}, indent=1)[:1500], tot_wall)
