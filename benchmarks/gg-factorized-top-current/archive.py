"""Extract the archived raw projections and numerical variations without recalculating or changing the campaigns."""
import argparse
import hashlib
from pathlib import Path

from inventory import SHARED, by_id, read, require, write

CAMPAIGN = "gg-nl-factored-top-20261208-q5zr"
SHORT = "gg-nl-bubble-le4-20261208-m3v9"
GHOST = "gg-ghost-light-schannel-born-20261208-k7q2"
RUNS = {
    "archived": "results_archived_mu_mt.json",
    "archived_N34": "results_archived_mu_mt_N34.json",
    "archived_N34_lambda4": "results_archived_mu_mt_N34_lam4.json",
    "archived_N34_rotated": "results_archived_rotated_N34.json",
    "archived_N34_linear": "results_archived_linear_N34.json",
    "archived_mu1": "results_archived_mu2_1GeV2.json",
    "le4": "results_rational_le4_mu_mt.json", "le4_N34": "results_rational_le4_mu_mt_N34.json",
    "q5zr": "results_rational_q5zr_mu_mt.json", "q5zr_N34": "results_rational_q5zr_mu_mt_N34.json",
}
CONTROLS = ("checks.json", "ward_check.json", "calibration_rational_le4.json",
            "madloop_comparison.json", "qq_topcurrent_native.json", "qq_topcurrent_sqrt1200_N44.json",
            "madloop-topcurrent/topcurrent-madloop.json")


def ordered(values):
    return [values[k] for k in sorted(values, key=int)]


def current_row(row, complex_key="born_interference_raw"):
    return {"complex_raw": ordered(row[complex_key]), "raw": ordered(row["two_re_raw"]), "exp": ordered(row["two_re_msbar"])}


def old_row(g):
    if g["class"].startswith("scaleless"):
        cert = g["certificate"]
        factors = (cert["factors"] or {}).get("factors", [])
        zero = cert["F_full_identically_zero"] or any(f["massless"] and f["F_zero"] for f in factors)
        require(g["value"] == 0 and zero, "Missing scaleless certificate")
        return {"class": g["class"], "raw": ["0"]*6, "exp": ["0"]*6, "complex_raw": [["0", "0"]]*6}
    exp = "two_re_exp_gammaE" if "two_re_exp_gammaE" in g else "two_re_msbar_exp2gammaE"
    return {"class": g["class"], "raw": ordered(g["two_re_raw"]), "exp": ordered(g[exp]),
            "complex_raw": [[v["re"], v["im"]] for v in ordered(g["born_interference_raw"])]}


def extract(root):
    hashes = {}
    def source(campaign, file):
        path = Path(campaign, file)
        target = root / path
        hashes[str(path)] = hashlib.sha256(target.read_bytes()).hexdigest()
        return read(target)

    for filename in ("README.md","kin.py","routes.py","hv.py","engine.py","oneloop.py","sectors.py","evaluate.py",
                     "select_graphs.py","checks.py","ward_check.py","qq_topcurrent.py","madloop_topcurrent.py","summarize.py"):
        path = Path(CAMPAIGN, filename)
        hashes[str(path)] = hashlib.sha256((root/path).read_bytes()).hexdigest()
    runs = {}
    for key, filename in RUNS.items():
        r = source(CAMPAIGN, filename)
        rows = by_id(r["graphs"])
        names = {g["name"]: k for k, g in rows.items()}
        timing = r["timing_seconds"]
        run = {
            "event": {"name": r["point"], "mt_GeV": r["mt_GeV"], "mh_GeV": r["mh_GeV"], "momenta_GeV": r["momenta_GeV"]},
            "mu2_GeV2": r["mu2_GeV2"], "basis": r["basis"], "rotation_seed": r["rotation_seed"],
            "quadrature": r["quadrature"], "born": r["born_spin_colour_sum_GeV-2"],
            "graphs": {k: current_row(g) for k, g in rows.items()}, "total": current_row(r["route_A_total"], "complex_raw"),
            "family_count": r["kernels"]["families"], "family_dimensions": sorted(v["n"] for v in r["kernels"]["meta"].values()),
            "historical_seconds": {**{k: timing[k] for k in ("imports", "setup_states_born", "numerators", "route_A_wall",
                                                              "end_to_end_wall", "end_to_end_cpu")},
                                   "kernels_wall": sum(r["kernels"]["wall_seconds"].values()),
                                   "kernels_cpu": sum(r["kernels"]["cpu_seconds"].values())}}
        if "route_B_group_first" in r:
            group = r["route_B_group_first"]
            run["group_first"] = {"complex_raw": ordered(group["complex_raw"]), "raw": ordered(group["two_re_raw"]),
                                  "families": [{"ids": sorted(names[n] for n in f["graphs"]), "raw": ordered(f["two_re_raw"])}
                                               for f in group["families"]]}
            run["historical_seconds"].update({"group_first_wall": group["seconds_wall"], "group_first_cpu": group["seconds_cpu"]})
        runs[key] = run
    prior = {}
    for key, label in (("archived", "archived_mu_mt"), ("archived_mu1", "archived_mu2_1GeV2"), ("le4", "generic_rational_mu_mt")):
        r = source(SHORT, f"results_{label}.json")
        require(all(r[k] == runs[key]["event"][k] for k in ("mt_GeV", "mh_GeV", "momenta_GeV")) and
                r["mu2_GeV2"] == runs[key]["mu2_GeV2"], "Short-graph computation at different momenta, mass or scale")
        short = by_id(r["graphs"])
        prior[key] = {"short": {k: old_row(g) for k, g in short.items() if key != "le4" or k in SHARED}}
        if key == "le4":
            continue
        ghost = source(GHOST, "results.json" if key == "archived" else "results_mu2_1GeV2.json")
        require(abs(float(ghost["mu2_GeV2"])-r["mu2_GeV2"]) < 1e-10 and
                int(ghost["points"]["archived"]["s_GeV2"]) == 250000, "Different ghost-partner event or scale")
        prior[key]["factorized"] = {k: old_row(g) for k, g in by_id(ghost["points"]["archived"]["graphs"]).items()}
    return {
        "schema": "gg-top-current-production-v1", "run_sources": RUNS, "source_sha256": hashes,
        "runs": runs, "prior": prior, "controls": {name: source(CAMPAIGN, name) for name in CONTROLS},
        "short_precision": source(SHORT, "precision.json"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original_checks", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    require(not args.out.exists(), "Use a fresh output path")
    write(args.out, extract(args.original_checks))


if __name__ == "__main__":
    main()
