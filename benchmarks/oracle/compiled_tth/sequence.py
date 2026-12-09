"""Time first visits to different points in one initialized official process, then revisit the original point."""

import argparse
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from comparison import compare, gz, mp, points, require


def sequence(exe, precision, workers, names):
    geometry = points()
    require(len(names) >= 2, "At least two event visits are required")
    arguments = [x for name in names for x in geometry[name]["input"]]
    data = gz(HERE / "compiled-values.json.gz")
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    ran = subprocess.run(
        [str(exe.resolve()), precision, str(workers), "1", "0", *arguments],
        capture_output=True,
        text=True,
        check=True,
    )
    elapsed = time.perf_counter() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    values = [{} for name in names]
    stages = [{} for name in names]
    other = {}
    for line in ran.stdout.splitlines():
        t = line.split()
        if t[0] == "F":
            values[0][",".join(t[1:3])] = mp.mpc(*t[3:])
        elif t[0] == "TIME":
            if t[1] in ("full_0", "chart"):
                stages[0][t[1].replace("full_0", "full")] = float(t[2])
            else:
                other[t[1]] = float(t[2])
        elif t[0] == "NEXT_F":
            values[int(t[1])][",".join(t[2:4])] = mp.mpc(*t[4:])
        elif t[0] == "NEXT_TIME":
            stages[int(t[1])][t[2]] = float(t[3])
        elif t[0] != "ROOT":
            raise ValueError(f"Unexpected output: {line}")
    out = []
    for index, (point, v, timing) in enumerate(zip(names, values, stages, strict=True)):
        reference = data[f"{point}.{precision}.{8 if precision == 'dp' else 32}"][
            "functions"
        ]
        require(
            v.keys() == reference.keys() and len(v) == 211, "Incomplete sequence vector"
        )
        differences = compare(
            {key: (v[key], mp.mpc(*ref)) for key, ref in reference.items()},
            "separate new-process evaluation at the same point and precision",
        )
        require(
            mp.mpf(differences["max_scaled"]["value"])
            < mp.mpf("2e-10" if precision == "dp" else "2e-24"),
            "Persistent process failed the separate-process numerical comparison",
        )
        out.append(
            {
                "point": point,
                "previous_visits": names[:index].count(point),
                "timings_seconds": timing,
                "functions_vs_separate_process": differences,
            }
        )
    return {
        "precision": precision,
        "workers": workers,
        "points": out,
        "process_seconds": elapsed,
        "driver_timers_seconds": other,
        "child_user_seconds": after.ru_utime - before.ru_utime,
        "child_sys_seconds": after.ru_stime - before.ru_stime,
        "library_stderr": ran.stderr,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable", type=Path)
    p.add_argument("--precision", choices=["dp", "dd"], default="dp")
    p.add_argument("--workers", type=int, default=32)
    p.add_argument(
        "--order",
        nargs="+",
        choices=["archived", "paper1", "fresh"],
        default=["archived", "paper1", "fresh", "archived"],
        help="visit these physical events in the given order in a single evaluator process",
    )
    a = p.parse_args()
    print(
        json.dumps(
            sequence(a.executable, a.precision, a.workers, a.order),
            sort_keys=True,
            indent=2,
        )
    )
