"""Transport complete physical banks from published boundary tables and verify the numerical output."""

import argparse
import concurrent.futures
import datetime
from decimal import Decimal, getcontext
import json
import os
from pathlib import Path
import subprocess
import tarfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ROUTES = {
    "T1_E_s0via1": ("T1", "s0-via-s1", "chart"),
    "T2_E_s0via1": ("T2", "s0-via-s1", "chart"),
    "ZT2_E_s0via1": ("ZT2", "s0-via-s1", "chart"),
    "T1_E_s4": ("T1", "s4", "chart"),
    "T2_E_s4": ("T2", "s4", "chart"),
    "ZT2_E_s4import": ("ZT2", "s4", "chart"),
    "T1_E_s1": ("T1", "s1", "chart"),
    "ZT2_E_s1": ("ZT2", "s1", "chart"),
    "T2_EZ_s0via1": ("T2", "s0-via-s1", "crossed_family_chart"),
    "T2_EZ_s4": ("T2", "s4", "crossed_family_chart"),
}


def coefficient_agreement(src, got, where):
    """Every coefficient must agree with the release within the combined native error; bitwise status is recorded."""
    getcontext().prec = 60
    differing, scaled, ratio = 0, Decimal(0), Decimal(0)
    for a, b in zip(src["masters"], got["masters"], strict=True):
        if a["row"] != b["row"]:
            raise ValueError(f"{where}: row order differs")
        for x, y in zip(a["coefficients"], b["coefficients"], strict=True):
            if x == y:
                continue
            differing += 1
            d = ((Decimal(x["re"]) - Decimal(y["re"])) ** 2 + (Decimal(x["im"]) - Decimal(y["im"])) ** 2).sqrt()
            size = (Decimal(x["re"]) ** 2 + Decimal(x["im"]) ** 2).sqrt()
            err = Decimal(x["abs_error"]) + Decimal(y["abs_error"])
            if x["weight"] != y["weight"] or d > err:
                raise ValueError(f"{where}: row {a['row']} weight {x['weight']} differs beyond the combined error")
            scaled = max(scaled, d / max(Decimal(1), size))
            ratio = max(ratio, d / err if err else Decimal(0))
    return {"bitwise_identical_coefficients": differing == 0, "differing_coefficients": differing,
            "max_scaled_difference": f"{scaled:.3e}", "max_difference_over_combined_error": f"{ratio:.3e}"}


def run_one(event, name, args, reference, points):
    family, route, column = ROUTES[name]
    chart = points[event][column]
    stem = args.output / event / name
    stem.parent.mkdir(parents=True, exist_ok=True)
    destination = stem.with_suffix(".json")
    if destination.exists():
        raise ValueError(f"Output already exists: {destination}")
    later = args.inputs / "ancillary/numeric/ZT2.m" if (family, route) == ("ZT2", "s4") else "-"
    argv = [str(args.binary), str(args.inputs / "anc"), family, route, ",".join(chart), str(later), "12", "10", "1", "1"]
    if args.launcher:
        argv.insert(0, str(args.launcher))
    start = time.perf_counter()
    with stem.with_suffix(".part").open("xb") as output, stem.with_suffix(".log").open("xb") as log:
        with subprocess.Popen(argv, stdout=output, stderr=log) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        if proc.returncode:
            raise RuntimeError(f"{name}: exit {proc.returncode}; see {log.name}")
    wall = time.perf_counter() - start
    got = json.loads(stem.with_suffix(".part").read_bytes())
    src = reference[f"{event}/{name}.json"]
    for k in ("family", "route", "rank", "rows", "chart_v12_v23_v34_v45_v15_mt2_q2", "source_chart",
              "lineage", "options", "registered_roots", "destination_root_sheets", "ordinary_roots_at_event",
              "all_destination_sheets_verified", "verified_digits"):
        if src[k] != got[k]:
            raise ValueError(f"{event}/{name}: routing data differ in {k}")
    agreement = coefficient_agreement(src, got, f"{event}/{name}")
    for old, new in zip(src["seconds"]["legs"], got["seconds"]["legs"], strict=True):
        for k in ("leg", "threshold_height", "waypoints", "charts", "verified_digits"):
            if old[k] != new[k]:
                raise ValueError(f"{event}/{name}: numerical path differs in {k}")
    stem.with_suffix(".part").rename(destination)
    return {"event": event, "route": name, "entries": 5 * got["rank"], "exact_routing_fields": True, **agreement,
            "process_wall_s": wall, "user_s": usage.ru_utime, "system_s": usage.ru_stime,
            "peak_rss_kib": usage.ru_maxrss, "stages": got["seconds"]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True, help="directory written by sources.py")
    p.add_argument("--binary", type=Path, required=True)
    p.add_argument("--launcher", type=Path, help="optional Symbolica environment launcher")
    p.add_argument("--output", type=Path, required=True, help="new result directory")
    p.add_argument("--event", choices=["archived", "fresh", "paper1"], action="append")
    p.add_argument("--route", choices=ROUTES, action="append", help="defaults to all ten checks/routes per event")
    p.add_argument("--jobs", type=int, default=1, help="parallel native processes, each with one transport worker")
    args = p.parse_args()
    if args.jobs < 1:
        p.error("--jobs must be positive")
    args.binary = args.binary.resolve()
    args.inputs = args.inputs.resolve()
    if args.launcher:
        args.launcher = args.launcher.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    if (args.output / "timings.json").exists():
        raise ValueError("Select a new output directory for an independent replay")
    points = json.loads((HERE / "events.json").read_bytes())
    with tarfile.open(HERE / "native-routes.tar.gz") as tar:
        reference = {m.name: json.load(tar.extractfile(m)) for m in tar if m.isfile()}
    tasks = [(e, n) for e in dict.fromkeys(args.event or points) for n in dict.fromkeys(args.route or ROUTES)]
    start = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_one, e, n, args, reference, points) for e, n in tasks]
        runs = [job.result() for job in futures]
    out = {"completed_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
           "parallel_native_processes": args.jobs, "transport_workers_per_process": 1,
           "group_wall_s": time.perf_counter() - start, "sum_user_s": sum(v["user_s"] for v in runs),
           "sum_system_s": sum(v["system_s"] for v in runs), "runs": runs}
    (args.output / "timings.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "runs"} | {"checks_passed": len(runs)}, indent=2))


if __name__ == "__main__":
    main()
