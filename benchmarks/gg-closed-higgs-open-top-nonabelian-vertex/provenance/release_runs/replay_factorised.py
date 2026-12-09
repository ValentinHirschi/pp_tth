"""Warm replay of the producer's frozen run_c.py with a factorised export (no producer file is modified).

The producer's run_c.py is read as text, its SHA-256 is checked against the pinned value, and two declared textual
insertions are applied before it is executed with __file__ pointing at the producer's scripts directory (so that its
own read-only imports resolve exactly as in production):

  1. after the per-helicity graph series are assembled: for every graph g, helicity h, measure t the factorised cells
         C[g,h,t][(o, k)] = i/(16 pi^2)^2 sum_s sum_sigma BC_s(h) J_s^sigma(o) F_sigma(k)
     (o = vertex order, k = closed-parent order, o + k <= 2) and the signed fine - coarse vertex-quadrature difference
     of every graph x helicity series;
  2. these are written to out["factorised"] and out["vertex_quadrature_signed_helicity"].

Every product coefficient is sum_{o+k=n} C[(o, k)], so the export is checked against the producer's own per-helicity
series inside this script (max abs residual written to out["factorised_closure"]).

Optional variants (each declared in the output):
  --vertex-numerator-d4   the open-vertex numerators N0 (ggg and gggg) evaluated at D = 4 instead of D = 4 - 2 eps
                          (mutation input only; the (2D - 2) Gamma(eps) gamma^sigma I0 term keeps D = 4 - 2 eps)
  --vertex-all-d4         as above AND the (2D - 2) coefficient of the Gamma(eps) gamma^sigma I0 term at D = 4 (the
                          review's TEST 5 "D -> 4" mutation)

Usage: python -B replay_factorised.py --point P --mu2 mt2 --ints FILE --atom-cache-in FILE --out FILE [--controls]
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
PRODUCER = ROOT / "checks/native-campaign/gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/scripts"
RUN_C_SHA256 = "c8ccaf6fc8d5a49ff0aa29178530e8fd7be42c54a8fef10e1106e04d75024e28"

ANCHOR1 = """    resc = {(nm, tag): [graph_series(nm, ih, tag, Jover=[Jc[(nm, ih, tag, s_)] for s_ in sidx_list(nm)]) for ih in H]
            for nm in names for tag in ("raw", "exp")}
"""
INSERT1 = """    # ---- [release export] factorised cells and signed vertex-quadrature differences per graph x helicity
    def _graph_cells(nm, ih, tag):
        rec = built[nm]
        bkey = form_keys[nm]
        nstruct = len(rec["colours"])
        cells = {}
        for s_ in range(nstruct):
            sidx = 0 if nstruct == 1 else s_ + 1
            Js = J[(nm, ih, tag, sidx)]
            for sg in range(4):
                Fs = F[(bkey, ih, "phys", sg, tag)]
                for o, Jv in Js.items():
                    if Jv[sg] == 0:
                        continue
                    for kk, x in Fs.items():
                        if o + kk <= ORD_HI + 1:
                            cells[(o, kk)] = cells.get((o, kk), 0) + pre2 * BC[(nm, s_, ih)] * Jv[sg] * x
        return cells
    _FACT, _VQ, _clos = {}, {}, 0
    for nm in names:
        for tag in ("raw", "exp"):
            for ih in H:
                cl = _graph_cells(nm, ih, tag)
                ser = res[(nm, tag)][ih]
                for n_ in set(ser) | {o + kk for (o, kk) in cl}:
                    v_ = sum((x for (o, kk), x in cl.items() if o + kk == n_), mp.mpc(0))
                    _clos = max(_clos, abs(v_ - ser.get(n_, 0)))
                _FACT.setdefault(nm, {}).setdefault(tag, []).append(
                    {f"{o},{kk}": [float(mp.re(x)), float(mp.im(x))] for (o, kk), x in sorted(cl.items())})
                d_ = {n_: ser.get(n_, 0) - resc[(nm, tag)][ih].get(n_, 0) for n_ in range(ORD_LO, ORD_HI + 1)}
                _VQ.setdefault(nm, {}).setdefault(tag, []).append(
                    {str(n_): [float(mp.re(x)), float(mp.im(x))] for n_, x in d_.items()})
"""
ANCHOR2 = """    out["peak_rss_MiB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    return out
"""
INSERT2 = """    out["factorised"] = _FACT
    out["vertex_quadrature_signed_helicity"] = _VQ
    out["factorised_closure_max_abs"] = float(_clos)
"""


def load_patched():
    src_path = PRODUCER / "run_c.py"
    raw = src_path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == RUN_C_SHA256, "producer run_c.py bytes changed"
    src = raw.decode()
    assert src.count(ANCHOR1) == 1 and src.count(ANCHOR2) == 1, "patch anchors"
    src = src.replace(ANCHOR1, ANCHOR1 + INSERT1).replace(ANCHOR2, INSERT2 + ANCHOR2)
    mod = type(sys)("run_c_release_export")
    mod.__file__ = str(src_path)
    sys.modules["run_c_release_export"] = mod
    exec(compile(src, str(src_path) + " [release export patch]", "exec"), mod.__dict__)
    return mod


def main():
    argv = list(sys.argv[1:])
    d4 = "--vertex-numerator-d4" in argv
    d4all = "--vertex-all-d4" in argv
    if d4all:
        argv.remove("--vertex-all-d4")
        d4 = True
    if "--vertex-numerator-d4" in argv:
        argv.remove("--vertex-numerator-d4")
    rc = load_patched()
    if d4all:
        # (2D - 2) Gamma(eps) gamma^sigma I0 at D = 4 as well: declared textual mutation of vertex_c.vertex_series
        vsrc = (PRODUCER / "vertex_c.py").read_text()
        old_c, new_c = "{0: mp.mpf(6), 1: mp.mpf(-4)}", "{0: mp.mpf(6)}"
        assert vsrc.count(old_c) == 1
        exec(compile(vsrc.replace(old_c, new_c), str(PRODUCER / "vertex_c.py") + " [D=4 mutation]", "exec"), rc.vc.__dict__)
    if d4:
        import mpmath as mp
        vc = rc.vc
        o_ggg, o_gggg = vc.numerator_N0_ggg, vc.numerator_N0_gggg
        vc.numerator_N0_ggg = lambda K, p_in, k, xt, xB, Dval: o_ggg(K, p_in, k, xt, xB, mp.mpf(4))
        vc.numerator_N0_gggg = lambda K, p_in, Kv, xt, xB, Dval, struct: o_gggg(K, p_in, Kv, xt, xB, mp.mpf(4), struct)
    sys.argv = [sys.argv[0]] + argv
    ap_out = None
    for i, x in enumerate(argv):
        if x == "--out":
            ap_out = argv[i + 1]
    import argparse
    ap = argparse.ArgumentParser()
    for opt, kw in (("--point", {"default": "archived"}), ("--mu2", {"default": "mt2"}), ("--ints", {"required": True}),
                    ("--n", {"type": int, "default": 40}), ("--atom-cache-in", {"default": None}),
                    ("--atom-cache-out", {"default": None}), ("--m-np", {"type": int, "default": 48}),
                    ("--m4-np", {"type": int, "default": 64}), ("--out", {"required": True})):
        ap.add_argument(opt, **kw)
    for flag in ("--ref-top", "--controls", "--cache-complex-only", "--cache-real-only"):
        ap.add_argument(flag, action="store_true")
    a = ap.parse_args(argv)
    out = rc.run(a)
    out["release_export"] = {"producer_run_c_sha256": RUN_C_SHA256, "vertex_numerator_d4": d4, "vertex_all_d4": d4all,
                             "argv": [x if not x.startswith("/") else Path(x).name for x in argv]}
    Path(ap_out).write_text(json.dumps(out, indent=None, default=str))
    u = out["subsets"]["all32"]["raw"]
    print(a.point, a.mu2, "d4" if d4 else "", {k: u["two_re"][k] for k in ("-2", "-1", "0", "1")},
          {k: u["two_im"][k] for k in ("-2", "-1", "0", "1")}, "closure", out["factorised_closure_max_abs"],
          f"{out['timing_seconds']['total']:.0f}s", f"{out['peak_rss_MiB']:.0f}MiB", flush=True)


if __name__ == "__main__":
    main()
