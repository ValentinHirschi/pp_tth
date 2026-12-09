"""Grouped lower-set reconstruction of many rank-3 words of mask 158 (same method as sparse3.py).

The batched pipeline costs almost the same per point for 1 or 171 words (measured), so words are
reconstructed in GROUPS sharing one probe set: the union of the words' per-entry lower sets.
Low-memory: chunk results are streamed (imap) into one preallocated (entries x points) array
holding only the group's nonzero entries; interpolation is in place.  Each entry is still checked
against its OWN lower set, and on off-grid holdout points; per-word result files are written in
the sparse3 format so lift3.py / validate3.py apply unchanged.

subcommands:
  degrees  OUTDIR WID...            shared random lines for all given words (skip existing files)
  plan     DEGDIR OUT.json WID...   greedy grouping by ptbar rank / lower-set size, memory capped
  recon    PLAN.json GROUP PRIME OUTDIR [--workers W] [--chunk C] [--seed S] [--holdouts H]
"""

import argparse
import json
import random
import resource
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sparse3 as S  # noqa: E402
from cert import newton_np  # noqa: E402
from lowerset import LowerSet, lower_set_from_constraints  # noqa: E402

NAMES = None


def cmd_degrees(a):
    wids = [w for w in a.wids if not (Path(a.outdir) / f"{w}.json").exists()]
    if not wids:
        return
    P = a.prime
    rng = random.Random(20261209 + P)
    z0 = np.array([rng.randrange(2, P - 1) for _ in S.AX], dtype=np.int64)
    lines = {}
    for j, v in enumerate(S.AX):
        d = np.zeros(7, dtype=np.int64)
        d[j] = 1
        lines[v] = d

    def rnd(ax):
        d = np.zeros(7, dtype=np.int64)
        for j in ax:
            d[j] = rng.randrange(1, P)
        return d
    lines["rat"], lines["a"], lines["kin"] = rnd(S.R_AX), rnd(S.A_AX), rnd(S.A_AX + S.R_AX)
    lines["joint1"], lines["joint2"] = rnd(range(7)), rnd(range(7))
    n = a.npts
    ts = np.arange(1, n + 1, dtype=np.int64)
    Z = np.concatenate([(z0[None, :] + ts[:, None] * d[None, :]) % P for d in lines.values()])
    words = [S.word_of(w) for w in wids]
    ents_all, owner = [], []
    for wi, w in enumerate(words):
        names, ents = S.load_entries(w)
        ents_all += ents
        owner += [wi] * len(ents)
    t0 = time.perf_counter()
    N, good = sample_group(words, names, ents_all, Z, P, a.workers, 1000)
    tp = time.perf_counter() - t0
    if not good.all():
        raise SystemExit("non-generic line point")
    degs = [{} for _ in ents_all]
    for li, key in enumerate(lines):
        C = newton_np(ts.tolist(), N[:, li * n:(li + 1) * n], P)
        for i in range(len(ents_all)):
            nz = np.nonzero(C[i])[0]
            dg = int(nz[-1]) if len(nz) else -1
            if dg > n - 6:
                raise SystemExit(f"{wids[owner[i]]} line {key}: degree {dg} too close to {n}")
            degs[i][key] = dg
    od = Path(a.outdir)
    for wi, w in enumerate(wids):
        idx = [i for i in range(len(ents_all)) if owner[i] == wi]
        out = {"wid": w, "word": list(words[wi]), "prime": P, "points_per_line": n, "probe_points": int(len(Z)),
               "probe_seconds_shared": tp, "shared_lines_words": len(wids),
               "entries": [{"row": ents_all[i][1], "degrees_adapted": degs[i], "cert_degrees_original": ents_all[i][3]} for i in idx]}
        out["max_degrees_adapted"] = {k: max(degs[i][k] for i in idx) for k in lines}
        out["joint_lines_agree"] = all(degs[i]["joint1"] == degs[i]["joint2"] for i in idx)
        (od / f"{w}.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"words": len(wids), "probe_points": int(len(Z)), "probe_seconds": tp,
                      "joint_agree": all(d["joint1"] == d["joint2"] for d in degs)}))


def _chunk_sel(args):
    X, E, P, words, HS, sel = args
    import vfield
    rows, wl, vals, good, roots, tim = vfield.batch(S.M, X, E, P, words=words, Hs=HS)
    widx = {w: i for i, w in enumerate(wl)}
    ridx = {r: j for j, r in enumerate(rows)}
    out = np.stack([vals[widx[w], ridx[r]] if r in ridx else np.zeros(len(E), dtype=np.int64) for w, r in sel])
    return out, good


def sample_group(words, names, ents, Z, P, workers, chunk):
    """Streamed: returns N (entries x points) = probe * D and the generic mask."""
    X, E, H = S.to_native(Z, P)
    n = len(E)
    sel = [(tuple(e[0]), e[1]) for e in ents]
    N = np.zeros((len(ents), n), dtype=np.int64)
    good = np.zeros(n, dtype=bool)
    starts = list(range(0, n, chunk))
    jobs = ((X[i:i + chunk], E[i:i + chunk], P, list(words), H[i:i + chunk], sel) for i in starts)
    if workers <= 1 or len(starts) == 1:
        it = map(_chunk_sel, jobs)
        for i, (v, g) in zip(starts, it):
            N[:, i:i + len(g)] = v
            good[i:i + len(g)] = g
    else:
        with get_context("fork").Pool(min(workers, len(starts))) as pool:
            for i, (v, g) in zip(starts, pool.imap(_chunk_sel, jobs, chunksize=1)):
                N[:, i:i + len(g)] = v
                good[i:i + len(g)] = g
    # denominators, in blocks of points (no large temporaries)
    for i in range(0, n, 20000):
        D = S.den_values(names, ents, Z[i:i + 20000], P)
        N[:, i:i + 20000] = N[:, i:i + 20000] * D % P
    return N, good


def word_lowerset(degdoc):
    K, cons = S.build_lowerset(degdoc)
    return K, cons


def cmd_plan(a):
    rows = []
    for w in a.wids:
        d = json.loads((Path(a.degdir) / f"{w}.json").read_text())
        K, _ = word_lowerset(d)
        rows.append((d["max_degrees_adapted"]["a"], len(K), w, len(d["entries"]), K))
    rows.sort(key=lambda r: (r[0], r[1]))
    groups, cur, curK, curE = [], [], None, 0
    def flush():
        if cur:
            groups.append({"wids": [r[2] for r in cur], "union_points": int(len(curK)), "entries": curE,
                           "sum_of_word_points": int(sum(r[1] for r in cur))})
    for r in rows:
        nk = r[4] if curK is None else S.unique_rows(np.concatenate([curK, r[4]]))
        ne = curE + r[3]
        if cur and (ne * len(nk) * 8 * 2 > a.mem_mb * 2 ** 20 or len(nk) > a.max_points or
                    len(nk) > a.max_growth * max(curK.shape[0], r[1])):
            flush()
            cur, curK, curE = [r], r[4], r[3]
        else:
            cur.append(r)
            curK, curE = nk, ne
    flush()
    for i, g in enumerate(groups):
        g["name"] = f"g{i:02d}"
    doc = {"groups": groups, "total_union_points": sum(g["union_points"] for g in groups),
           "total_sum_of_word_points": sum(g["sum_of_word_points"] for g in groups), "words": len(rows),
           "mem_cap_MB": a.mem_mb, "max_points": a.max_points}
    Path(a.out).write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: v for k, v in doc.items() if k != "groups"}))
    for g in groups:
        print(g["name"], len(g["wids"]), g["entries"], g["union_points"], g["sum_of_word_points"])


def cmd_recon(a):
    plan = json.loads(Path(a.plan).read_text())
    g = next(x for x in plan["groups"] if x["name"] == a.group)
    P = a.prime
    t0 = time.perf_counter()
    words, ents, cons, degdocs, owner = [], [], [], [], []
    Ks = []
    for wi, w in enumerate(g["wids"]):
        d = json.loads((Path(a.degdir) / f"{w}.json").read_text())
        names, e = S.load_entries(S.word_of(w))
        K, c = S.build_lowerset(d)
        if [x["row"] for x in d["entries"]] != [x[1] for x in e]:
            raise SystemExit("entry order mismatch")
        words.append(S.word_of(w))
        ents += e
        cons += c
        owner += [wi] * len(e)
        degdocs += d["entries"]
        Ks.append(K)
    K = S.unique_rows(np.concatenate(Ks))
    rng = random.Random(a.seed * 1000003 + P + int(a.group[1:]))
    maxk = K.max(axis=0)
    nodes = []
    for j in range(7):
        s = set()
        while len(s) < maxk[j] + 1:
            s.add(rng.randrange(2, P - 1))
        nodes.append(sorted(s))
    L = LowerSet(K, nodes, P)
    Zh = np.array([[rng.randrange(2, P - 1) for _ in range(7)] for _ in range(a.holdouts)], dtype=np.int64)
    Zall = np.concatenate([L.points(), Zh])
    tset = time.perf_counter() - t0
    t1 = time.perf_counter()
    N, good = sample_group(words, names, ents, Zall, P, a.workers, a.chunk)
    tprobe = time.perf_counter() - t1
    if not good.all():
        raise SystemExit(f"{(~good).sum()} non-generic points; change --seed")
    Nh = N[:, L.n:].copy()
    N = np.ascontiguousarray(N[:, :L.n])
    t2 = time.perf_counter()
    C = L.interpolate(N)
    del N
    tint = time.perf_counter() - t2
    t3 = time.perf_counter()
    pred = L.evaluate(C, Zh)
    od = Path(a.outdir)
    od.mkdir(parents=True, exist_ok=True)
    allok = True
    summary = []
    for wi, w in enumerate(g["wids"]):
        idx = [i for i in range(len(ents)) if owner[i] == wi]
        viol = hold = notatt = 0
        nzc = []
        for li, i in enumerate(idx):
            con = cons[i]
            nz = C[i] != 0
            if con is None:
                viol += int(nz.sum())
            else:
                viol += int((nz & ~S.in_entry_set(K, con)).sum())
                dg = degdocs[i]["degrees_adapted"]
                for j, v in enumerate(S.AX):
                    notatt += int(K[nz, j].max() != dg[v]) if nz.any() else 1
            hold += int((pred[i] != Nh[i]).sum())
            nzc.append((li, np.nonzero(nz)[0], i))
        np.savez_compressed(od / f"{w}-{P}.npz",
                            ent=np.concatenate([np.full(len(ix), li, dtype=np.int32) for li, ix, _ in nzc]),
                            exp=np.concatenate([K[ix] for _, ix, _ in nzc]).astype(np.int8),
                            res=np.concatenate([C[i, ix] for _, ix, i in nzc]))
        meta = {"wid": w, "word": list(words[wi]), "prime": P, "seed": a.seed, "axes": list(S.AX),
                "rows": [ents[i][1] for i in idx], "group": a.group, "group_words": len(g["wids"]),
                "lower_set_points": int(L.n), "word_own_lower_set_points": int(len(Ks[wi])),
                "tensor_box_points": int(np.prod(maxk + 1)), "holdout_points": a.holdouts,
                "nonzero_coefficients": int(sum(len(ix) for _, ix, _ in nzc)),
                "outside_entry_set_nonzero": viol, "holdout_mismatches": hold, "degrees_not_attained": notatt,
                "drop_control": None}
        (od / f"{w}-{P}.json").write_text(json.dumps(meta) + "\n")
        allok &= not (viol or hold or notatt)
        summary.append((w, viol, hold, notatt))
    tchk = time.perf_counter() - t3
    gmeta = {"group": a.group, "prime": P, "words": len(g["wids"]), "entries": len(ents), "lower_set_points": int(L.n),
             "sum_of_word_lower_sets": int(sum(len(k) for k in Ks)), "tensor_box_points": int(np.prod(maxk + 1)),
             "holdouts": a.holdouts, "all_checks_passed": bool(allok),
             "failed_words": [s for s in summary if any(s[1:])],
             "seconds": {"setup": tset, "probes": tprobe, "interpolation": tint, "checks_and_write": tchk},
             "maxrss_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
             "maxrss_children_MB": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024,
             "cpu_seconds_self_and_children": sum(resource.getrusage(x).ru_utime + resource.getrusage(x).ru_stime
                                                  for x in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)),
             "workers": a.workers, "chunk": a.chunk}
    (od / f"group-{a.group}-{P}.json").write_text(json.dumps(gmeta) + "\n")
    print(json.dumps(gmeta))
    if not allok:
        sys.exit("consistency check failed")


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    d = sp.add_parser("degrees")
    d.add_argument("outdir")
    d.add_argument("wids", nargs="+")
    d.add_argument("--prime", type=int, default=2147482867)
    d.add_argument("--npts", type=int, default=60)
    d.add_argument("--workers", type=int, default=8)
    p = sp.add_parser("plan")
    p.add_argument("degdir")
    p.add_argument("out")
    p.add_argument("wids", nargs="+")
    p.add_argument("--mem-mb", type=int, default=700)
    p.add_argument("--max-points", type=int, default=250000)
    p.add_argument("--max-growth", type=float, default=1.6)
    r = sp.add_parser("recon")
    r.add_argument("plan")
    r.add_argument("group")
    r.add_argument("prime", type=int)
    r.add_argument("outdir")
    r.add_argument("--degdir", default=str(S.CAMP / "out/deg-all"))
    r.add_argument("--workers", type=int, default=8)
    r.add_argument("--chunk", type=int, default=1500)
    r.add_argument("--seed", type=int, default=0)
    r.add_argument("--holdouts", type=int, default=40)
    a = ap.parse_args()
    {"degrees": cmd_degrees, "plan": cmd_plan, "recon": cmd_recon}[a.cmd](a)


if __name__ == "__main__":
    main()
