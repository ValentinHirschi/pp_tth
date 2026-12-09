"""Task lists of the 3t1g cut check and their two-worker execution (needs mpmath; C++ binary built by replay.py).

original_tasks(): the pre-registered campaign of the private investigation, task for task (keys, order and stdin
    text identical to 01_run_independent_campaign.py run_event()), so every frozen C++ number can be replayed.
followup_tasks(): the post-protocol follow-up added for this release (NOT pre-registered, unblinded):
    higher quadrature orders N = 160/192/256, the squeezed contours (eta_w = 0.4 and eta_u = 0.4) at
    N = 128/192/256, all contour variants and Method A at a common order, wrong sheet and direct mu^2 = 1 at matched
    orders, and the closed-top reference shift on the exact on-shell chart, for all four direct calculations at
    both events.
mp50 jobs: the independent Python/mpmath (dps = 50) Method-B implementation at a stated order.

At most two worker processes are used; each runs one single-threaded box3t1g_hp process or one mpmath job.
"""
import concurrent.futures
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import inputs as I  # noqa: E402
import tasks as T  # noqa: E402


def original_tasks(ev_name, pt):
    """[(key, stdin)] of the frozen campaign for one event, in the original order (cold/warm first)."""
    ch_prim = T.make_chart(pt, "primary_binary64")
    ch_p5c = T.make_chart(pt, "p5_conserved")
    ch_dec = T.make_chart(pt, "decimal_parse")
    ch_os = T.make_chart(pt, "exact_onshell_test")
    ch_mt175 = T.make_chart(pt, "mt175_exact") if ev_name == "authors1TeV" else None
    ch_mt1p = T.make_chart(pt, "mt_plus_1pct") if ev_name == "authors1TeV" else None
    f = T.fmt_task
    cold = [("cold", f(128, ch_prim, 1, 1, "B", 96, 96)), ("warm", f(128, ch_prim, 1, 1, "B", 96, 96))]
    tl = []
    for pl in (1, 2):
        for n_tri in (64, 80, 100):
            tl.append((f"tri_pl{pl}_mt_N{n_tri}", f(128, ch_prim, pl, 1, "TRI", n_tri, n_tri)))
            tl.append((f"tri_pl{pl}_mu1_N{n_tri}", f(128, ch_prim, pl, 1, "TRI", n_tri, n_tri, mu2="1.0")))
    for pr in I.PAIRS:
        gid, pl, o = pr["ids"][0], pr["placement"], pr["ord"]
        tl.append((f"{gid}_prec64_N96", f(64, ch_prim, pl, o, "B", 96, 96)))
        tl.append((f"{gid}_prec80_N96", f(80, ch_prim, pl, o, "B", 96, 96)))
        for nq in (48, 64, 96, 128):
            tl.append((f"{gid}_B_N{nq}", f(128, ch_prim, pl, o, "B", nq, nq)))
        tl.append((f"{gid}_B_ew0.4", f(128, ch_prim, pl, o, "B", 96, 96, ew=0.4)))
        tl.append((f"{gid}_B_ew1.3", f(128, ch_prim, pl, o, "B", 96, 96, ew=1.3)))
        tl.append((f"{gid}_B_eu0.4", f(128, ch_prim, pl, o, "B", 96, 96, eu=0.4)))
        tl.append((f"{gid}_B_eu1.2", f(128, ch_prim, pl, o, "B", 96, 96, eu=1.2)))
        tl.append((f"{gid}_B_shift", f(128, ch_prim, pl, o, "B", 96, 96, a1=0.35, ts=4.5)))
        for nq in (64, 96, 128):
            tl.append((f"{gid}_A_N{nq}", f(128, ch_prim, pl, o, "A", nq, nq)))
        tl.append((f"{gid}_C_N64", f(128, ch_prim, pl, o, "C", 64, 64)))
        tl.append((f"{gid}_C_N96", f(128, ch_prim, pl, o, "C", 96, 96)))
        tl.append((f"{gid}_C_onshell_N96", f(128, ch_os, pl, o, "C", 96, 96)))
        tl.append((f"{gid}_B_onshell_N96", f(128, ch_os, pl, o, "B", 96, 96)))
        tl.append((f"{gid}_ctrl_wrong_sheet", f(128, ch_prim, pl, o, "B", 96, 96, i0=+1)))
        tl.append((f"{gid}_ctrl_direct_mu1", f(128, ch_prim, pl, o, "B", 96, 96, mu2="1.0")))
        r1, r2 = T.ref_shift_refs(ch_prim, pl)
        tl.append((f"{gid}_ctrl_ref_shift", f(128, ch_prim, pl, o, "B", 96, 96, r1_ref=r1, r2_ref=r2)))
        tl.append((f"{gid}_ctrl_evanescent", f(128, ch_prim, pl, o, "B", 64, 64, evan=1)))
        tl.append((f"{gid}_chart_p5_cons", f(128, ch_p5c, pl, o, "B", 96, 96)))
        tl.append((f"{gid}_chart_decimal", f(128, ch_dec, pl, o, "B", 96, 96)))
        if ch_mt175 is not None:
            tl.append((f"{gid}_chart_mt175", f(128, ch_mt175, pl, o, "B", 96, 96)))
        if ch_mt1p is not None and pr["ids"][0] in ("D4813", "D4819"):
            tl.append((f"{gid}_ctrl_mt1pct", f(128, ch_mt1p, pl, o, "B", 64, 64)))
    return cold, tl


FOLLOWUP_N = (160, 192, 256)
SQUEEZE_N = (128, 192, 256)
COMMON_N = 192


def followup_tasks(ev_name, pt):
    """[(key, stdin)] of the post-protocol follow-up for one event (all four direct calculations)."""
    ch = T.make_chart(pt, "primary_binary64")
    ch_os = T.make_chart(pt, "exact_onshell_test")
    f = T.fmt_task
    tl = []
    for pr in I.PAIRS:
        gid, pl, o = pr["ids"][0], pr["placement"], pr["ord"]
        for n in FOLLOWUP_N:
            tl.append((f"{gid}_B_N{n}", f(128, ch, pl, o, "B", n, n)))
        for n in SQUEEZE_N:
            tl.append((f"{gid}_B_ew0.4_N{n}", f(128, ch, pl, o, "B", n, n, ew=0.4)))
            tl.append((f"{gid}_B_eu0.4_N{n}", f(128, ch, pl, o, "B", n, n, eu=0.4)))
        n = COMMON_N
        tl.append((f"{gid}_B_ew1.3_N{n}", f(128, ch, pl, o, "B", n, n, ew=1.3)))
        tl.append((f"{gid}_B_eu1.2_N{n}", f(128, ch, pl, o, "B", n, n, eu=1.2)))
        tl.append((f"{gid}_B_shift_N{n}", f(128, ch, pl, o, "B", n, n, a1=0.35, ts=4.5)))
        for m in (192, 256):
            tl.append((f"{gid}_A_N{m}", f(128, ch, pl, o, "A", m, m)))
            tl.append((f"{gid}_ctrl_wrong_sheet_N{m}", f(128, ch, pl, o, "B", m, m, i0=+1)))
            tl.append((f"{gid}_ctrl_direct_mu1_N{m}", f(128, ch, pl, o, "B", m, m, mu2="1.0")))
        r1, r2 = T.ref_shift_refs(ch, pl)
        tl.append((f"{gid}_ctrl_ref_shift_N{n}", f(128, ch, pl, o, "B", n, n, r1_ref=r1, r2_ref=r2)))
        r1, r2 = T.ref_shift_refs(ch_os, pl)
        tl.append((f"{gid}_onshell_B_N{n}", f(128, ch_os, pl, o, "B", n, n)))
        tl.append((f"{gid}_onshell_ref_shift_N{n}", f(128, ch_os, pl, o, "B", n, n, r1_ref=r1, r2_ref=r2)))
        tl.append((f"{gid}_onshell_C_N128", f(128, ch_os, pl, o, "C", 128, 128)))
        tl.append((f"{gid}_C_N128", f(128, ch, pl, o, "C", 128, 128)))
    return tl


def quick_tasks(ev_name, pt):
    """A small subset of original_tasks() for the quick fresh-build check (about one minute)."""
    _, tl = original_tasks(ev_name, pt)
    keep = {"authors1TeV": ("D4813_B_N96", "D4813_C_N96", "D4813_ctrl_wrong_sheet", "D4819_B_N96", "D4819_C_N96",
                            "tri_pl1_mt_N80"),
            "archived": ("D4813_B_N96", "D4813_C_N96")}[ev_name]
    return [t for t in tl if t[0] in keep]


def _cost(key):
    """Rough relative cost for ordering (B/A ~ N^2; C/TRI cheap; an mpmath N job ~ 8x a C++ job of the same N)."""
    import re
    m = re.search(r"_N(\d+)", key)
    n = int(m.group(1)) if m else 96
    if key.startswith("mp50"):
        return 8 * n * n
    if "_C_" in key or key.startswith("tri_"):
        return 0.03 * n * n / 96
    if "evanescent" in key or "mt1pct" in key:
        n = 64
    return n * n


def _sha(text):
    import hashlib
    return hashlib.sha256(text.encode()).hexdigest()


def _atomic_new(path, obj):
    """Write a NEW file atomically; never replaces an existing one."""
    import json
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    tmp.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    try:
        os.link(tmp, path)          # fails if path exists
    finally:
        tmp.unlink()


def _job(kind, key, spec, binary, ckdir, deadline):
    """One task in one worker process: skip if checkpointed, stop if past the deadline, else run and checkpoint."""
    import json
    import resource
    import subprocess
    import time
    from pathlib import Path
    ck = Path(ckdir) / f"{key}.json"
    if ck.exists():
        return key, "cached"
    if deadline and time.time() > deadline:
        return key, "deferred"
    t0 = time.time()
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    c0 = time.process_time()
    if kind == "cpp":
        proc = subprocess.run([str(binary)], input=spec["stdin"], text=True, capture_output=True, check=True)
        lines = proc.stdout.strip().splitlines()
        if len(lines) != 1:
            raise SystemExit(f"{key}: expected one output line")
        rec = json.loads(lines[0])
        tm = {"wall_ms_reported": rec.pop("wall_ms")}
    else:
        import importlib
        m50 = importlib.import_module(spec.get("module", "box3t1g_mp50"))
        res = m50.run_mp50_verification(I.point(spec["event"]), None, spec["n"], spec["n"], [spec["gid"]])
        rec = res["pairs"][spec["gid"]]
        tm = {"wall_s_reported": rec.pop("wall_s")}
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    tm["wall_s"] = round(time.time() - t0, 3)
    tm["cpu_s"] = round((r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime) + (time.process_time() - c0), 3)
    _atomic_new(Path(ckdir) / "timing" / f"{key}.json", tm)
    _atomic_new(ck, {"spec_sha256": spec["sha"], "physics": rec})
    return key, "ran"


def run_checkpointed(binary, jobs, ckdir, deadline=None, workers=2):
    """Run [(kind, key, spec)] on at most `workers` single-thread processes with per-task atomic checkpoints.

    spec: {"stdin": ...} for kind "cpp", {"event", "n", "gid"} for kind "mp50"; spec["sha"] identifies the inputs.
    Returns (physics {key: record}, timing {key: record}, missing [keys]).  A checkpoint whose spec hash differs
    from the requested job is never reused or overwritten: the run stops.
    """
    import json
    from pathlib import Path
    ckdir = Path(ckdir)
    (ckdir / "timing").mkdir(parents=True, exist_ok=True)
    for kind, key, spec in jobs:
        spec["sha"] = _sha(spec["stdin"]) if kind == "cpp" else _sha(f"mp50|{spec['event']}|{spec['n']}|{spec['gid']}"
                                                                     + (f"|{spec['module']}" if "module" in spec else ""))
        ck = ckdir / f"{key}.json"
        if ck.exists() and json.loads(ck.read_text())["spec_sha256"] != spec["sha"]:
            raise SystemExit(f"checkpoint {ck} belongs to different inputs; use a new --out-dir")
    order = sorted(jobs, key=lambda j: -_cost(j[1]))
    status = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_job, k, key, spec, str(binary), str(ckdir), deadline) for k, key, spec in order]
        for fu in concurrent.futures.as_completed(futs):
            key, st = fu.result()
            status[key] = st
    phys, timing, missing = {}, {}, []
    for _, key, _ in jobs:
        ck = ckdir / f"{key}.json"
        if ck.exists():
            phys[key] = json.loads(ck.read_text())["physics"]
            tp = ckdir / "timing" / f"{key}.json"
            timing[key] = json.loads(tp.read_text()) if tp.exists() else None
        else:
            missing.append(key)
    return phys, timing, missing, status


def cpp_jobs(task_list):
    return [("cpp", k, {"stdin": t}) for k, t in task_list]


def mp50_jobs(event, n, gids):
    return [("mp50", f"mp50_N{n}_{g}", {"event": event, "n": n, "gid": g}) for g in gids]


def mp50fix_jobs(event, n, gids):
    """Post-protocol: the corrected mpmath module (src/box3t1g_mp50_taylorfix.py; README sec. 7)."""
    return [("mp50", f"mp50fix_N{n}_{g}", {"event": event, "n": n, "gid": g, "module": "box3t1g_mp50_taylorfix"})
            for g in gids]
