"""Independent MadLoop 3.7.0 one-loop open-top current (d d~ > t t~ h, loop particles exactly {t, g})
at the archived 500 GeV event and the authors' 1 TeV event, z-beam, all helicities, real (mode 2) and
imaginary (mode 3) projectors, mu_R = 1 GeV, bare (UV couplings zeroed, R2 kept).  Reuses the
generator/evaluator of benchmarks/gg-factorized-top-current/madloop_control.py unchanged.
  python -B madloop_points.py MG5_BIN WORKDIR OUT.json
"""
import json, re, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "benchmarks" / "gg-factorized-top-current"))
sys.path.insert(0, str(ROOT / "benchmarks" / "oracle"))
from inventory import require  # noqa: E402
from reproduce import evaluate, generate  # noqa: E402
from reproduce_full import install_projections  # noqa: E402
import kin  # noqa: E402

SELECT = "set(loop_pdgs)==set([6,21])"


def main(mg5, work, out):
    t0 = time.perf_counter()
    work = Path(work).resolve(); work.mkdir(parents=True, exist_ok=True)
    require(not any(work.iterdir()), "empty work directory")
    sub = generate(Path(mg5).resolve(), work, "topcurrent", "d d~", SELECT, 1)
    log = (work / "topcurrent-generation.log").read_text()
    counts = re.search(r"Contributing diagrams generated: (\d+) Born, (\d+) loops, (\d+) R2, (\d+) UV", log)
    require(counts and tuple(map(int, counts.groups())) == (2, 11, 6, 32), "wrong MadLoop filter")
    install_projections(sub, False, 1, work / "projectors-build.log")
    t_build = time.perf_counter() - t0
    arch = kin.load_point()
    auth = json.loads((HERE.parent / "fixtures" / "authors-point.json").read_text())
    runs = [(arch["mt"], arch["mh"], [("archived", 1.0, [list(map(float, p)) for p in arch["momenta"]])]),
            (auth["mt_GeV"], auth["mh_GeV"], [("authors1tev", 1.0, auth["momenta_GeV"])])]
    res = {"selector": SELECT, "generated": dict(zip(("born", "loops", "r2", "uv"), map(int, counts.groups()))),
           "mu_R_GeV": 1.0, "rows": {}}
    for mt, mh, points in runs:
        for mode in (2, 3):
            rows = evaluate(sub, points, mt, mh, work / f"eval-{points[0][0]}-{mode}.log", 9, projector=mode)
            for (pt, hel), vals in rows.items():
                res["rows"].setdefault(f"{pt}|{hel}", {})[f"mode{mode}"] = list(vals)
    res["seconds"] = {"generate_build": t_build, "total": time.perf_counter() - t0}
    Path(out).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["seconds"]))


if __name__ == "__main__":
    main(*sys.argv[1:4])
