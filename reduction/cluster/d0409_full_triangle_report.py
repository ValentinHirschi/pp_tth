"""Collect the checks, costs and hashes of a full light-triangle replay directory.

Usage: python -B d0409_full_triangle_report.py WORKDIR > checks.json
"""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STAGES = ("generic", "s215", "both-euler", "both-shift")
LANES = ("D0409", "D0410", "joint", "D0409_low")


def read(p):
    return json.loads(Path(p).read_bytes())


def sha256(p):
    return hashlib.sha256((ROOT / p).read_bytes()).hexdigest()


def plan_stats(p):
    d = read(p)
    return {"family": d.get("family", "T1"), "input_targets": d["input_targets"], "scaleless": d["scaleless"],
            "sectors": len(d["sectors"]),
            "selected_equations": sum(len(s["selected_ordinary_seed_and_operator"]) for s in d["sectors"]),
            "definitions": sum(len(s["definitions"]) for s in d["sectors"]),
            "largest_seed_limits": max((s["attempts"][-1]["limits"] for s in d["sectors"]), key=lambda x: (x[2], x[0], x[1])),
            "seconds": d["seconds"]}


def fit_stats(p):
    d = read(p)
    return {"raw_directions": len(d["raw_labels"]), "primes": len(d["primes"]), "CRT_bits": d["CRT_bits"],
            "regulator_probes": d["all_regulator_attempts"], "training": d["training_regulators"],
            "off_training": d["off_training_regulators"], "fresh_fields": len(d["final_independent_fields"]),
            "max_pole_order": max(t["pole_order_at_zero"] for t in d["terms"]), "seconds": d["seconds"]}


def main(work):
    w = Path(work)
    out = {"schema": "pp-tth.d0409.full-triangle-checks.v1"}
    out["census"] = read(w / "census.json")["stages"]
    out["identity_check"] = read(w / "identity-check.json")["fields"]
    out["bubbles"] = {}
    for st, mode in (("both-euler", "x"), ("both-shift", "y")):
        for l in LANES:
            p = w / st / f"bubble-{l}.json"
            if p.exists():
                out["bubbles"][f"{mode}-{l}"] = read(p)
    out["plans"], out["fits"], out["python_replays"], out["T1_insertion_checks"], out["T2"] = {}, {}, {}, {}, {}
    for st in STAGES:
        for f in ("T1", "T2"):
            p = w / st / f"plan-{f}.json"
            if p.exists():
                out["plans"][f"{st}-{f}"] = plan_stats(p)
            for l in LANES:
                q = w / st / f"fit-{f}-{l}.json"
                if q.exists():
                    out["fits"][f"{st}-{f}-{l}"] = fit_stats(q)
            for prime in ("1400000023", "1600000009"):
                r = w / st / f"python-{f}-{prime}.json"
                if r.exists():
                    out["python_replays"][f"{st}-{f}-{prime}"] = read(r)
        for l in LANES:
            p = w / st / f"physical-T1-{l}.json"
            if p.exists():
                d = read(p)
                out["T1_insertion_checks"][f"{st}-{l}"] = {"literal_paper_Insertion_checks": d["literal_paper_Insertion_checks"],
                                                           "highest_canonical_order_needed": d["highest_canonical_order_needed"]}
            p = w / st / f"canonical-T2-{l}.json"
            if p.exists():
                d = read(p)
                out["T2"][f"{st}-{l}"] = {"literal_T2_Insertion_checks": d["literal_T2_Insertion_checks"],
                                          "maximum_canonical_weight_needed": d["maximum_canonical_weight_needed"],
                                          "exact_quartic_pole": d["exact_quartic_pole"]}
    s = w / "s215"
    out["sector215"] = {}
    p = s / "plan-S215.json"
    if p.exists():
        d = read(p)
        out["sector215"]["plan"] = {k: d[k] for k in ("dots", "isp_degree", "seeds", "nonempty_rows", "processed_rows",
                                                      "resolved_target_count", "unresolved_target_count") if k in d}
        out["sector215"]["plan"]["selected_sources"] = len(d["selected_sources"])
    for l in LANES:
        p = s / f"w215-{l}.json"
        if p.exists():
            d = read(p)
            out["sector215"][f"fit-{l}"] = {k: d.get(k) for k in ("crt_primes", "crt_modulus_bits", "training_evaluations",
                                                                  "per_prime_off_fit_verifications", "attempted_evaluations",
                                                                  "heldout_fresh_primes", "seconds")}
            if isinstance(out["sector215"][f"fit-{l}"]["crt_primes"], list):
                out["sector215"][f"fit-{l}"]["crt_primes"] = len(out["sector215"][f"fit-{l}"]["crt_primes"])
    t = w / "times.tsv"
    if t.exists():
        out["seconds"] = {r.split("\t")[0]: float(r.split("\t")[1]) for r in t.read_text().splitlines() if r.strip()}
    out["primary_inputs_sha256"] = {p: sha256(p) for p in (
        "benchmarks/two-loop-D0409-uncut-scalar-numerator.json.gz",
        "benchmarks/two-loop-D0410-uncut-scalar-numerator.json.gz",
        "benchmarks/two-loop-D0409-D0410-charge-conjugation.json",
        "benchmarks/two-loop-D0409-matched-masters.json",
        "benchmarks/two-loop-D0409-independent-sources.json",
        "benchmarks/two-loop-D0409-T2-matched-masters.json",
        "benchmarks/two-loop-D0409-subsector-roots.json",
        "benchmarks/two-loop-D0937-planar-daughters.json",
        "benchmarks/two-loop-eight-line-classification.json",
        "reduction/fixtures/two-loop-gg-d0409-source.json",
        "reduction/fixtures/two-loop-gg-d0409-scaleless-sectors.json",
        "reduction/fixtures/two-loop-gg-d0409-next-e9-daughters-ordinary.json.gz",
        "checks/oracle/two-loop/2312.08131v2/anc/T1/basis.m",
        "checks/oracle/two-loop/2312.08131v2/anc/T2/basis.m",
        "checks/oracle/two-loop/2611.12661v1/ancillary/pentagonbasis_weight0.m",
    )}
    return out


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
