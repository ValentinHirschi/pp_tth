"""Single entry point of the calculator; every job writes into a fresh output directory, never into the package.

  python -B calc/cli.py production --point archived --tag mt --mu2 mt2 --closed-checks --out-dir OUT
  python -B calc/cli.py ndeg|poles|direct --point authors1TeV --tag mt --out-dir OUT

Output: OUT/<job>/<point>-<tag>.json (refused if it exists), OUT/engine-tree (shared, byte-checked inputs) and, with
--scalars record, OUT/scalars/<job>-<point>-<tag>.json.gz (the ledger of every OneLOop call of the job).
Scalars: table (default; the ledgers shipped in fixtures/, no library needed), live or record (OneLOop built by
external/build_externals.py; --ext DIR or PPTTH_EXT).  OUT must lie outside the package directory.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import platform  # noqa: E402
import resource  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
sys.path.insert(0, str(HERE))


def parse(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("job", choices=["production", "ndeg", "poles", "direct"])
    ap.add_argument("--point", required=True, choices=["archived", "authors1TeV"])
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--scalars", default="table", choices=["table", "live", "record"])
    ap.add_argument("--ext", default=None)
    ap.add_argument("--ledger", action="append", default=None, help="scalar ledger(s) for --scalars table")
    ap.add_argument("--step", default="mt", help="numerator probe radius: mt (calibrated) or GeV (1 = original)")
    ap.add_argument("--basis", default="unit", choices=["unit", "skew"])
    ap.add_argument("--mu2", default="mt2")
    ap.add_argument("--ref-top", action="store_true")
    ap.add_argument("--shift", default=None)
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--closed-checks", action="store_true")
    ap.add_argument("--tensor-lib", default="pv", choices=["pv", "coli", "dd"])
    ap.add_argument("--graphs", default="D2884,D3148,D3337,D3344,D3352,D3354,D2888,D3152")
    ap.add_argument("--nq", type=int, default=40)
    return ap.parse_args(argv)


def sanitize(argv, out_dir, ext):
    """Recorded command lines carry no host paths: the output and external-library directories become placeholders."""
    rep = {str(out_dir): "<OUT>"}
    if ext:
        rep[str(Path(ext).resolve())] = "<EXT>"
        rep[str(ext)] = "<EXT>"
    res = []
    for x in argv:
        for k, v in rep.items():
            x = x.replace(k, v)
        res.append(x)
    return res


def main(argv=None):
    a = parse(argv)
    out_dir = Path(a.out_dir).resolve()
    if out_dir == PKG or PKG in out_dir.parents:
        raise SystemExit("--out-dir must lie outside the package (shipped results are immutable)")
    dest = out_dir / a.job / f"{a.point}-{a.tag}.json"
    if dest.exists():
        raise SystemExit(f"refusing to overwrite {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if a.ext:
        os.environ["PPTTH_EXT"] = str(Path(a.ext).resolve())
    ledgers = a.ledger or sorted(str(p) for p in (PKG / "fixtures").glob("scalars-*.json.gz"))
    t0 = time.perf_counter()
    import common
    common.setup(out_dir, a.scalars, a.ext, ledgers)
    import numpy
    import mpmath
    import sympy
    t_setup = time.perf_counter() - t0
    mod = {"production": "run_d", "ndeg": "check_ndeg", "poles": "check_poles", "direct": "check_direct"}[a.job]
    m = __import__(mod)
    out = m.run(a)
    be = common.scalars.backend()
    raw_argv = [a.job] + (sys.argv[2:] if argv is None else list(argv)[1:])
    out["job"] = {"argv": sanitize(raw_argv, out_dir, a.ext),
                  "scalars": be.name, "ledger_hits": getattr(be, "hits", None),
                  "python": platform.python_version(), "numpy": numpy.__version__, "mpmath": mpmath.__version__,
                  "sympy": sympy.__version__, "machine": platform.machine(), "system": platform.system(),
                  "engine_setup_seconds": t_setup, "wall_seconds": time.perf_counter() - t0,
                  "ru_maxrss_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                  "process_cpu_seconds": time.process_time()}
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=1))
    os.replace(tmp, dest)
    if be.name == "record":
        lp = out_dir / "scalars" / f"{a.job}-{a.point}-{a.tag}.json.gz"
        lp.parent.mkdir(parents=True, exist_ok=True)
        lp.write_bytes(gzip.compress(json.dumps(be.ledger, sort_keys=True).encode(), mtime=0))
    print(f"wrote {dest} ({out['job']['wall_seconds']:.1f} s)")


if __name__ == "__main__":
    main()
