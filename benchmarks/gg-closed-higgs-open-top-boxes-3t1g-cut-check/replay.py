#!/usr/bin/env python3
"""Opt-in fresh build and integration of the 3t1g cut check, out of tree.

    python -B replay.py --out-dir OUT --set quick                 # build + 8 tasks vs the frozen values (~2 min)
    python -B replay.py --out-dir OUT --set original              # the whole pre-registered campaign, both events,
                                                                  #   C++ + mpmath N80, vs every frozen number (~25 min)
    python -B replay.py --out-dir OUT --set followup              # the post-protocol follow-up, both events (~1 h)
    python -B replay.py --out-dir OUT --set rootcause             # first-review float64 integrator diagnosis (~2 min)
    python -B replay.py --out-dir OUT --set mp50fix               # post-protocol corrected mpmath module, N = 128,
                                                                  #   all 8 cells (~10 min; no C++ build)
    python -B replay.py --out-dir OUT --set quick,original,rootcause

Requirements: g++ with libquadmath (__float128; GCC >= 12 tested with 15.2), python >= 3.10 with mpmath (all
sets except rootcause) and numpy (rootcause).  OUT must be new or empty and outside this package; nothing in the
package or in an existing directory is ever written.  Every task is checkpointed atomically
(OUT/checkpoints/<set>/<event>/<key>.json, timing beside it); --resume continues an interrupted run in the same OUT
and runs only the missing tasks, --max-minutes bounds one invocation (exit status 3 while incomplete).  At most two single-threaded worker processes are used;
OMP/OpenBLAS/MKL/numexpr are pinned to one thread.

Physics outputs go to OUT/physics/*.json, wall/CPU timings to OUT/timing/*.json (never mixed), and the comparison
against the shipped fixtures to OUT/compare/*.json.  The exit status is non-zero if any comparison fails its
tolerance (float128 C++ and mpmath records: 1e-28 relative unless bitwise; numpy float64 records: bitwise or 1e-12).
"""
import argparse
import gzip
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

PKG = Path(__file__).resolve().parent
sys.path.insert(0, str(PKG / "src"))

import inputs as I  # noqa: E402

SETS = ("quick", "original", "followup", "rootcause", "mp50fix")
NO_BUILD = ("rootcause", "mp50fix")
CXXFLAGS = ["-O3", "-std=gnu++17", "-Wall", "-Wextra"]


def fixture(path):
    b = (PKG / path).read_bytes()
    return json.loads(gzip.decompress(b) if path.endswith(".gz") else b)


def wjson(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise SystemExit(f"refusing to overwrite {path}")
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    tmp.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    os.replace(tmp, path)


def check_out_dir(out):
    out = Path(out).resolve()
    if out == PKG or PKG in out.parents:
        raise SystemExit("--out-dir must be outside the package")
    if out.exists() and any(out.iterdir()):
        raise SystemExit("--out-dir must be new or empty (no retry ever overwrites earlier outputs)")
    out.mkdir(parents=True, exist_ok=True)
    return out


def build(out, timing):
    cxx = os.environ.get("CXX", "g++")
    exe = out / "build/box3t1g_hp"
    exe.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    cmd = [cxx, *CXXFLAGS, str(PKG / "src/box3t1g_hp.cpp"), "-lquadmath", "-o", str(exe)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    (out / "build/compile.log").write_text(p.stdout + p.stderr)
    if p.returncode:
        raise SystemExit(f"compilation failed, see {out / 'build/compile.log'}")
    ver = subprocess.run([cxx, "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    timing["build"] = {"wall_s": round(time.time() - t0, 3), "compiler": ver}
    return exe, ver


def rel(a, b):
    import mpmath as mp
    mp.mp.dps = 50
    za = [mp.mpf(x) for x in (a if isinstance(a, list) else [a])]
    zb = [mp.mpf(x) for x in (b if isinstance(b, list) else [b])]
    num = mp.sqrt(sum((x - y) ** 2 for x, y in zip(za, zb)))
    den = mp.sqrt(sum(y ** 2 for y in zb))
    return float(num / den) if den else float(num)


class Cmp:
    def __init__(self, tol):
        self.tol, self.rows, self.bad = tol, [], 0

    def add(self, key, field, new, ref, tol=None):
        tol = self.tol if tol is None else tol
        bitwise = new == ref
        try:
            r = 0.0 if bitwise else rel(new, ref)
        except (ValueError, TypeError):      # non-numeric field that differs: a failure, never a crash
            r = float("inf")
        ok = bitwise or r <= tol
        self.bad += not ok
        self.rows.append({"key": key, "field": field, "bitwise": bitwise, "rel": r, "tol": tol, "ok": ok})

    def summary(self):
        return {"compared": len(self.rows), "bitwise": sum(r["bitwise"] for r in self.rows),
                "failed": self.bad, "max_rel": max([r["rel"] for r in self.rows] or [0.0]), "rows": self.rows}


def frozen_locations(ev, key):
    """(path in the frozen event record, field of the C++ record) for an original-campaign key."""
    out = []
    if key in ("cold", "warm"):
        return [(("pairs", "D4813", "quadrature_ladder", "N96", "M_0"), "M_0")]
    if key.startswith("tri_"):
        _, pl, scale, n = key.split("_")
        if n != "N100":
            return []
        pn = "g1H" if pl == "pl1" else "g2H"
        sfx = "mt" if scale == "mt" else "mu1"
        return [(("closed_top_triangles", pn, f"F0_{sfx}"), "F0"), (("closed_top_triangles", pn, f"F1_{sfx}"), "F1")]
    gid, rest = key.split("_", 1)
    P = ("pairs", gid)
    m = {
        "prec64_N96": [(P + ("precision_ladder", "float64_N96", "M_0"), "M_0")],
        "prec80_N96": [(P + ("precision_ladder", "float80_N96", "M_0"), "M_0")],
        "C_N64": [(P + ("method_C_cutkosky", "primary_fixture_N64_2Im"), "M_0_2Im")],
        "C_N96": [(P + ("method_C_cutkosky", "primary_fixture_N96_2Im"), "M_0_2Im")],
        "C_onshell_N96": [(P + ("method_C_cutkosky", "exact_onshell_chart_cutkosky_2Im"), "M_0_2Im")],
        "B_onshell_N96": [(P + ("method_C_cutkosky", "exact_onshell_chart_methodB_2Im"), "M_0[1]")],
        "ctrl_wrong_sheet": [(P + ("controls", "wrong_sheet", "M_0_wrong_sheet"), "M_0")],
        "ctrl_direct_mu1": [(P + ("controls", "direct_mu2_1_transport", "direct_M_0_mu1"), "M_0")],
        "ctrl_ref_shift": [(P + ("controls", "closed_top_ref_shift", "M_0_ref_shifted"), "M_0")],
        "ctrl_evanescent": [(P + ("controls", "evanescent_HV", "evan_M_m1"), "M_m1")],
        "chart_p5_cons": [(P + ("chart_sensitivity", "p5_conserved_vs_primary", "M_0_p5_conserved"), "M_0")],
        "chart_decimal": [(P + ("chart_sensitivity", "decimal_parse_vs_binary64", "M_0_decimal"), "M_0")],
        "chart_mt175": [(P + ("chart_sensitivity", "mt175_exact_vs_fixture", "M_0_mt175_exact"), "M_0")],
    }
    if rest in m:
        return m[rest]
    if rest.startswith("B_N"):
        out = [(P + ("quadrature_ladder", rest[2:], "M_0"), "M_0"), (P + ("quadrature_ladder", rest[2:], "M_m1"), "M_m1")]
        if rest == "B_N128":
            out += [(P + ("anchor_raw_mu_mt", f), f) for f in ("J_m1", "J_0", "F0_J0", "F1_Jm1")]
        return out
    if rest.startswith("B_e") or rest == "B_shift":
        return [(P + ("contour_ladder", rest, "M_0"), "M_0")]
    if rest.startswith("A_N"):
        return [(P + ("method_A_ladder", rest[2:], "M_0"), "M_0")]
    return []  # ctrl_mt1pct: only derived shifts were frozen (checked in verify.py via the follow-up record)


def dig(d, path):
    for p in path:
        d = d[p]
    return d


def field(rec, f):
    return rec["M_0"][1] if f == "M_0[1]" else rec[f]


def compare_original(phys, ev, cmp):
    frozen = fixture("fixtures/investigation/results/independent_3t1g_frozen.json.gz")["events"][ev]
    for k, rec in phys.items():
        for path, f in frozen_locations(ev, k):
            cmp.add(f"{ev}:{k}", f, field(rec, f), dig(frozen, path))


def expected_keys(name, only):
    import campaign as C
    out = {}
    for ev in I.EVENTS:
        pt = I.point(ev)
        if name == "quick":
            jobs = C.cpp_jobs(C.quick_tasks(ev, pt))
        elif name == "original":
            cold, tl = C.original_tasks(ev, pt)
            jobs = C.cpp_jobs(cold) + C.cpp_jobs(tl) + C.mp50_jobs(ev, 80, I.DIRECT)
        elif name == "mp50fix":
            jobs = C.mp50fix_jobs(ev, 128, I.DIRECT)
        else:
            tl = C.followup_tasks(ev, pt)
            gids = I.DIRECT
            if only:
                gids = [g for g in I.DIRECT if g in only.split(",")]
                tl = [t for t in tl if t[0].split("_", 1)[0] in gids]
            jobs = C.cpp_jobs(tl) + C.mp50_jobs(ev, 128, gids)
        out[ev] = jobs
    return out


def run_set(name, out, exe, timing, args, deadline):
    """Returns (physics or None if incomplete, comparison summary, missing count)."""
    import campaign as C
    if name == "rootcause":
        import rootcause as RC
        ck = out / "checkpoints/rootcause/rootcause.json"
        if ck.exists():
            res = json.loads(ck.read_text())
        else:
            t0 = time.time()
            c0 = time.process_time()
            res = RC.run()
            timing["rootcause"] = {"wall_s": round(time.time() - t0, 3), "cpu_s": round(time.process_time() - c0, 3)}
            ck.parent.mkdir(parents=True, exist_ok=True)
            C._atomic_new(ck, res)
            res = json.loads(ck.read_text())   # compare plain JSON numbers, exactly as checkpointed (no numpy scalars)
        cmp = Cmp(1e-12)
        ref = PKG / "fixtures/rootcause/rootcause.json"
        if ref.exists():
            RC.compare(res, json.loads(ref.read_text()), cmp)
            return res, cmp.summary(), 0
        return res, {"compared": 0, "computed_only": True,
                     "note": "no shipped root-cause fixture: computed only; its substantive oracle is the public first-review "
                             "table (verify.py)"}, 0
    cmp = Cmp(1e-28)
    phys_all, missing_all = {}, 0
    frozen = fixture("fixtures/investigation/results/independent_3t1g_frozen.json.gz")["events"]
    shipped = {ev: fixture(f"fixtures/followup/followup-{ev}.json.gz") for ev in I.EVENTS} \
        if name == "followup" and (PKG / "fixtures/followup/followup-archived.json.gz").exists() else None
    if name == "mp50fix" and (PKG / "fixtures/followup/mp50-taylorfix-N128.json.gz").exists():
        shipped = fixture("fixtures/followup/mp50-taylorfix-N128.json.gz")["events"]
    for ev, jobs in expected_keys(name, args.only).items():
        ckdir = out / "checkpoints" / name / ev
        if name == "original":  # cold then warm, sequential on one worker, as in the original campaign
            ph0, tm0, miss0, _ = C.run_checkpointed(exe, jobs[:2], ckdir, deadline, workers=1)
            ph1, tm1, miss1, _ = C.run_checkpointed(exe, jobs[2:], ckdir, deadline)
            ph, tm, miss = {**ph0, **ph1}, {**tm0, **tm1}, miss0 + miss1
        else:
            ph, tm, miss, _ = C.run_checkpointed(exe, jobs, ckdir, deadline)
        timing[f"{name}:{ev}"] = tm
        missing_all += len(miss)
        if miss:
            continue
        phys_all[ev] = ph
        if name in ("quick", "original"):
            compare_original({k: v for k, v in ph.items() if not k.startswith("mp50")}, ev, cmp)
            for k, r in ph.items():
                if k.startswith("mp50"):
                    gid = k.rsplit("_", 1)[1]
                    ref = frozen[ev]["pairs"][gid]["precision_ladder"]["mpmath_dps50_N80"]
                    cmp.add(f"{ev}:{k}", "M_0", r["M_0"], ref["M_0"])
                    cmp.add(f"{ev}:{k}", "M_m1", r["M_m1"], ref["M_m1"])
        elif shipped and name == "mp50fix":
            for k, rec in ph.items():
                gid = k.rsplit("_", 1)[1]
                for f in ("M_0", "M_m1", "F0", "F1", "J_0", "J_m1"):
                    cmp.add(f"{ev}:{k}", f, rec[f], shipped[ev][gid][f])
        elif shipped:
            sh = shipped[ev]
            for k, rec in ph.items():
                if k.startswith("mp50"):
                    gid = k.rsplit("_", 1)[1]
                    for f in ("M_0", "M_m1", "F0", "F1"):
                        cmp.add(f"{ev}:{k}", f, rec[f], sh["mp50_N128"][gid][f])
                    continue
                for f, v in rec.items():
                    if f not in ("prec", "method"):
                        cmp.add(f"{ev}:{k}", f, v, sh["cpp"][k][f])
    if missing_all:
        return None, {"incomplete": True, "missing": missing_all}, missing_all
    summ = cmp.summary()
    if name in ("followup", "mp50fix") and not shipped:
        summ = {"compared": 0, "computed_only": True, "note": f"no shipped {name} fixture: computed only"}
    elif summ["compared"] == 0:
        summ["failed"] = 1
        summ["note"] = "empty comparison against an existing reference: rejected"
    else:
        # coverage: every expected job key must appear in the comparison
        keys = {r["key"].split(":", 1)[1] for r in summ["rows"]}
        expect = {j[1] for jobs in expected_keys(name, args.only).values() for j in jobs}
        if name in ("quick", "original"):
            expect = {k for k in expect if k.startswith("mp50") or any(frozen_locations(ev, k) for ev in I.EVENTS)}
        lost = sorted(expect - keys)
        summ["coverage_missing_keys"] = lost
        if lost:
            summ["failed"] += 1
    return phys_all, summ, 0


def source_state():
    files = sorted(str(p.relative_to(PKG)) for p in (PKG / "src").rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    return {f: I.sha((PKG / f).read_bytes()) for f in files + ["replay.py"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--set", default="quick", help="comma-separated: " + ",".join(SETS))
    ap.add_argument("--only", default="", help="followup: restrict to these direct graphs (comma-separated)")
    ap.add_argument("--resume", action="store_true", help="continue an interrupted run in the same --out-dir "
                    "(only missing tasks run; existing checkpoints are never rewritten)")
    ap.add_argument("--max-minutes", type=float, default=0, help="stop launching new tasks after this time; "
                    "rerun with --resume (exit status 3 while incomplete)")
    args = ap.parse_args()
    sets = [s for s in args.set.split(",") if s]
    for s in sets:
        if s not in SETS:
            raise SystemExit(f"unknown set {s}")
    state = {"sets": sets, "only": args.only, "sources": source_state()}
    outp = Path(args.out_dir).resolve()
    if args.resume and (outp / "replay-state.json").exists():
        if json.loads((outp / "replay-state.json").read_text()) != state:
            raise SystemExit("--resume: the out-dir was started with other sets/options/sources")
        out = outp
    else:
        out = check_out_dir(args.out_dir)
        (out / "replay-state.json").write_text(json.dumps(state, indent=1, sort_keys=True) + "\n")
    deadline = time.time() + 60 * args.max_minutes if args.max_minutes else None
    t_all = time.time()
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    timing = {"host": {"python": sys.version.split()[0], "platform": platform.machine()}, "invocation_utc": stamp}
    exe = ver = None
    if any(s not in NO_BUILD for s in sets):
        exe = out / "build/box3t1g_hp"
        if exe.exists():
            ver = (out / "build/compiler.txt").read_text().strip()
        else:
            exe, ver = build(out, timing)
            (out / "build/compiler.txt").write_text(ver + "\n")
    bad, incomplete = 0, 0
    for s in sets:
        if (out / f"compare/{s}.json").exists():
            print(f"[{s}] already complete in this out-dir")
            bad += json.loads((out / f"compare/{s}.json").read_text()).get("failed", 0)
            continue
        t0 = time.time()
        phys, cmp, miss = run_set(s, out, exe, timing, args, deadline)
        timing[f"set:{s}"] = {"wall_s": round(time.time() - t0, 3)}
        if miss:
            incomplete += miss
            print(f"[{s}] INCOMPLETE: {miss} task(s) not yet run; rerun with --resume", flush=True)
            continue
        wjson(out / f"physics/{s}.json", phys)
        wjson(out / f"compare/{s}.json", cmp)
        bad += cmp.get("failed", 0)
        if cmp.get("computed_only"):
            print(f"[{s}] computed only (no shipped reference to compare with)", flush=True)
        else:
            print(f"[{s}] compared {cmp.get('compared')} values over all expected keys: {cmp.get('bitwise', 0)} bitwise, "
                  f"{cmp.get('failed', 0)} failed, max rel {cmp.get('max_rel', 0):.3e}", flush=True)
    timing["invocation_wall_s"] = round(time.time() - t_all, 3)
    import resource
    ru_c, ru_s = resource.getrusage(resource.RUSAGE_CHILDREN), resource.getrusage(resource.RUSAGE_SELF)
    timing["invocation_cpu_s"] = {"children": round(ru_c.ru_utime + ru_c.ru_stime, 3),
                                  "self": round(ru_s.ru_utime + ru_s.ru_stime, 3)}
    wjson(out / f"timing/invocation-{stamp}-{os.getpid()}.json", timing)
    print(f"invocation wall {timing['invocation_wall_s']} s, CPU children {timing['invocation_cpu_s']['children']} s"
          f" + self {timing['invocation_cpu_s']['self']} s; compiler: {ver}")
    sys.exit(3 if incomplete else (1 if bad else 0))


if __name__ == "__main__":
    main()
