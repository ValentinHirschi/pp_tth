"""External one-loop check with MadLoop 3.7.0 (d d~ > t t~ h, bare: every UV coupling zeroed, R2 kept,
mu_R = 1 GeV, z-beam, all helicities, real (mode 2) and imaginary (mode 3) Born projectors).

Two loop-content filters isolate the one-loop pieces that the light bubble multiplies:
  vertex : set(loop_pdgs)==set([1,21])            -> Abelian + g g g incoming-vertex diagrams
  selfen : set(loop_pdgs)<=set([21,82,-82])       -> gluon and ghost bubbles on the s-channel gluon
Because each piece is F(eps) x Born exactly, MadLoop's per-helicity coefficient divided by its own
per-helicity Born must be the same constant 2Re/2Im[F(eps) Gamma(1-eps)] for every helicity (MadLoop
extracts (4 pi)^eps / Gamma(1-eps); mu_R = 1 GeV).  Reuses benchmarks/oracle/reproduce.py unchanged.
  python -B madloop_partners.py MG5_BIN WORKDIR OUT.json
"""
import json
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "benchmarks" / "oracle"))
from reproduce import evaluate, generate  # noqa: E402
from reproduce_full import install_projections  # noqa: E402

SELECT = {"vertex": "set(loop_pdgs)==set([1,21])", "selfen": "set(loop_pdgs)<=set([21,82,-82])"}


def main(mg5, work, out):
    t0 = time.perf_counter()
    work = Path(work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        raise SystemExit("empty work directory required")
    arch = json.loads((HERE / "fixtures" / "archived-point.json").read_text())
    auth = json.loads((HERE / "fixtures" / "authors1tev-point.json").read_text())
    res = {"mu_R_GeV": 1.0, "filters": {}}
    for name, sel in SELECT.items():
        t1 = time.perf_counter()
        sub = generate(Path(mg5).resolve(), work, name, "d d~", sel, 4)
        log = (work / f"{name}-generation.log").read_text()
        counts = re.search(r"Contributing diagrams generated: (\d+) Born, (\d+) loops, (\d+) R2, (\d+) UV", log)
        install_projections(sub, False, 4, work / f"{name}-projectors-build.log")
        t_build = time.perf_counter() - t1
        rows = {}
        t2 = time.perf_counter()
        for e in (arch, auth):
            pts = [(e["name"], 1.0, e["momenta_GeV"])]
            for mode in (2, 3):
                r = evaluate(sub, pts, e["mt_GeV"], e["mh_GeV"], work / f"{name}-eval-{e['name']}-{mode}.log", 9, projector=mode)
                for (pt, hel), vals in r.items():
                    rows.setdefault(f"{pt}|{hel}", {})[f"mode{mode}"] = list(vals)
        res["filters"][name] = {"selector": sel,
                                "generated": dict(zip(("born", "loops", "r2", "uv"), map(int, counts.groups()))) if counts else log[-2000:],
                                "rows": rows, "seconds": {"generate_build": t_build, "evaluate_two_points": time.perf_counter() - t2}}
        print(name, res["filters"][name]["generated"], res["filters"][name]["seconds"], flush=True)
    res["seconds_total"] = time.perf_counter() - t0
    Path(out).write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])
