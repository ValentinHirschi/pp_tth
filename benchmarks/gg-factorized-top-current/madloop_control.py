"""Regenerate the independent one-loop open-top current in MadLoop 3.7.0."""
import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

from inventory import BENCH, FIXTURES, read, require

sys.path.insert(0, str(BENCH / "oracle"))
from reproduce import evaluate, generate
from reproduce_full import install_projections

SELECT = "set(loop_pdgs)==set([6,21])"


def beam_momenta(momenta, axis):
    energy = (float(momenta[0][0]) + float(momenta[1][0]))/2.
    first,second = [energy,0.,0.,0.],[energy,0.,0.,0.]
    spatial = {"x":1,"y":2,"z":3}[axis]
    first[spatial],second[spatial] = energy,-energy
    return [first,second,*momenta[2:]]


def run(executable, work, jobs):
    start = time.perf_counter()
    work.mkdir(parents=True, exist_ok=True)
    require(not any(work.iterdir()), "Use an empty MadLoop work directory")
    sub = generate(executable, work, "topcurrent", "d d~", SELECT, jobs)
    log = (work / "topcurrent-generation.log").read_text()
    counts = re.search(r"Contributing diagrams generated: (\d+) Born, (\d+) loops, (\d+) R2, (\d+) UV", log)
    require(counts and tuple(map(int, counts.groups())) == (2, 11, 6, 32), "Wrong MadLoop diagram filter or generation")
    loop_calls = (sub / "loop_CT_calls_1.f").read_text()
    loop_ids = [int(x) for x in re.findall(r"CutTools call for loop numbers (\d+)\s*$", loop_calls, flags=re.M)]
    require(sorted(loop_ids) == list(range(1, 12)), "Wrong number of generated CutTools diagrams")
    calls = (sub / "helas_calls_ampb_1.f").read_text()
    r2_calls = [line for line in calls.splitlines() if "CALL " in line and ",R2_" in line and "AMPL(" in line]
    r2 = sorted({x for line in r2_calls for x in re.findall(r",\s*(R2_[A-Z0-9_]+)(?=,)", line)})
    require(len(r2_calls) == 6 and r2 == ["R2_GQQ", "R2_QQQ", "R2_QQT", "R2_TTH"], "Wrong quark, gluon or Higgs rational term")
    install_projections(sub, False, jobs, work / "projectors-build.log")
    inputs = json.loads((BENCH / "one-loop-probes.json").read_text())["ttH_MadLoop"]["runs"]
    runs = [(173.3, 125., [(p["id"], 1.0, p["momenta_E_px_py_pz_GeV"]) for p in inputs])]
    for name in ("le4", "q5zr"):
        pt = read(FIXTURES / f"{name}-point.json")
        runs.append((pt["mt_GeV"], pt["mh_GeV"], [(name, 1., pt["momenta_GeV"])]))
    out = {"selector": SELECT, "generated": dict(zip(("born", "loops", "r2", "uv"), map(int, counts.groups()))),
           "cuttools_loop_numbers": loop_ids, "r2_couplings": r2, "mu_R_GeV": 1., "rows": {}, "rotated_rows":{}}
    for mt, mh, points in runs:
        extra = [(name+"_"+axis,scale,beam_momenta(momenta,axis)) for name,scale,momenta in points
                 if name in ("archived","le4","q5zr") for axis in ("x","y")]
        for mode in (2, 3):
            log_path = work / f"topcurrent-{points[0][0]}-{mode}.log"
            rows = evaluate(sub, points+extra, mt, mh, log_path, 9, projector=mode)
            for (pt, hel), vals in rows.items():
                axis_rows = out["rotated_rows"] if pt.endswith(("_x","_y")) else out["rows"]
                axis_rows.setdefault(f"{pt}|{hel}", {})[f"mode{mode}"] = list(vals)
    require(len(out["rows"]) == 7*17 and len(out["rotated_rows"]) == 6*17, "Missing a MadLoop point, beam or helicity")
    out["generation_build_evaluation_wall_seconds"] = time.perf_counter()-start
    (work / "topcurrent-madloop.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mg5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    os.environ["OMP_NUM_THREADS"] = "1"
    run(args.mg5.resolve(), args.work.resolve(), args.jobs)
