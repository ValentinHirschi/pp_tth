"""Kinematic charts, C++ task records and the single-thread task runner (needs mpmath).

make_chart() and fmt_task() are the private investigation's functions (01_run_independent_campaign.py, sha256
556f48b8...) with no change other than this module boundary, so the stdin text sent to box3t1g_hp is byte-identical
to what produced the frozen predictions.

Every C++ output line is split into a physics record (all fields except wall_ms) and a timing record (wall_ms
plus the host-independent task key), so timing never enters a physics file or a manifest-pinned value.
"""
import json
import resource
import subprocess
import time
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 50


def f2mp_binary64(x):
    fr = Fraction(x)
    return mp.mpf(fr.numerator) / mp.mpf(fr.denominator)


def f2s_binary64(x):
    return mp.nstr(f2mp_binary64(x), 42)


def f2s_decimal(x):
    return mp.nstr(mp.mpf(str(x)), 42)


CHARTS = ("primary_binary64", "mt175_exact", "p5_conserved", "decimal_parse", "mt_plus_1pct", "exact_onshell_test")


def make_chart(pt, chart_name):
    """Exact 42-digit string inputs for the requested kinematic chart (see README section 3)."""
    if chart_name == "primary_binary64":
        p = [[f2s_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = f2mp_binary64(pt["mt_GeV"])
        mh_mp = f2mp_binary64(pt["mh_GeV"])
    elif chart_name == "mt175_exact":
        p = [[f2s_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = mp.mpf("175.0")
        mh_mp = f2mp_binary64(pt["mh_GeV"])
    elif chart_name == "p5_conserved":
        p_mp = [[f2mp_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        p5_c = [p_mp[0][i] + p_mp[1][i] - p_mp[2][i] - p_mp[3][i] for i in range(4)]
        p_mp[4] = p5_c
        p = [[mp.nstr(c, 42) for c in v] for v in p_mp]
        mt_mp = f2mp_binary64(pt["mt_GeV"])
        mh2_c = p5_c[0]**2 - p5_c[1]**2 - p5_c[2]**2 - p5_c[3]**2
        mh_mp = mp.sqrt(mh2_c)
    elif chart_name == "decimal_parse":
        p = [[f2s_decimal(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = mp.mpf(str(pt["mt_GeV"]))
        mh_mp = mp.mpf(str(pt["mh_GeV"]))
    elif chart_name == "mt_plus_1pct":
        p = [[f2s_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = f2mp_binary64(pt["mt_GeV"]) * mp.mpf("1.01")
        mh_mp = f2mp_binary64(pt["mh_GeV"])
    elif chart_name == "exact_onshell_test":
        # exact on-shell, exactly momentum-conserving chart from p1, p2 and the spatial parts of p3, p4
        p_mp = [[f2mp_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = f2mp_binary64(pt["mt_GeV"])
        mt2_mp = mt_mp * mt_mp
        p1_ = [p_mp[0][0], mp.mpf(0), mp.mpf(0), p_mp[0][0]]
        p2_ = [p_mp[1][0], mp.mpf(0), mp.mpf(0), -p_mp[1][0]]
        p3_ = [mp.sqrt(mt2_mp + p_mp[2][1]**2 + p_mp[2][2]**2 + p_mp[2][3]**2), p_mp[2][1], p_mp[2][2], p_mp[2][3]]
        p4_ = [mp.sqrt(mt2_mp + p_mp[3][1]**2 + p_mp[3][2]**2 + p_mp[3][3]**2), p_mp[3][1], p_mp[3][2], p_mp[3][3]]
        p5_ = [p1_[i] + p2_[i] - p3_[i] - p4_[i] for i in range(4)]
        mh2_ = p5_[0]**2 - p5_[1]**2 - p5_[2]**2 - p5_[3]**2
        mh_mp = mp.sqrt(mh2_)
        p = [[mp.nstr(c, 42) for c in v] for v in (p1_, p2_, p3_, p4_, p5_)]
    else:
        raise ValueError(chart_name)
    return {"p": p, "mt": mp.nstr(mt_mp, 42), "mh": mp.nstr(mh_mp, 42), "mt2": mp.nstr(mt_mp * mt_mp, 42),
            "mt_mp": mt_mp, "mh_mp": mh_mp}


def fmt_task(prec, chart, pl, ord_, method, n1, n2,
             mu2=None, r1_ref=None, r2_ref=None, evan=0,
             ew=0.8, eu=0.8, a1=0.5, ts=3.0, i0=-1):
    p = chart["p"]
    mu2_s = chart["mt2"] if mu2 is None else mu2
    r1_s = p[1] if r1_ref is None else r1_ref
    r2_s = p[0] if r2_ref is None else r2_ref
    return "\n".join([
        str(prec),
        " ".join(p[0]), " ".join(p[1]), " ".join(p[2]), " ".join(p[3]), " ".join(p[4]),
        f"{chart['mt']} {chart['mh']} {mu2_s}",
        " ".join(r1_s), " ".join(r2_s),
        f"{pl} {ord_} {evan} {method} {n1} {n2} {ew} {eu} {a1} {ts} {i0}",
    ]) + "\n"


def ref_shift_refs(chart, pl):
    """Closed-top gluon reference r_a -> p3, other reference unchanged (as in the private campaign)."""
    r1 = chart["p"][2] if pl == 1 else chart["p"][1]
    r2 = chart["p"][0] if pl == 1 else chart["p"][2]
    return r1, r2


def run_batch(binary, task_list):
    """Run [(key, stdin_text), ...] through one box3t1g_hp process (one single-threaded worker).

    Returns ({key: physics_record}, {key: timing_record}).
    """
    inp = "".join(t for _, t in task_list)
    t0 = time.time()
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    proc = subprocess.run([str(binary)], input=inp, text=True, capture_output=True, check=True)
    lines = proc.stdout.strip().splitlines()
    if len(lines) != len(task_list):
        raise SystemExit(f"expected {len(task_list)} output lines, got {len(lines)}")
    phys, timing = {}, {}
    for (k, _), line in zip(task_list, lines):
        rec = json.loads(line)
        timing[k] = {"wall_ms": rec.pop("wall_ms")}
        phys[k] = rec
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    timing["__batch__"] = {"wall_s": round(time.time() - t0, 3),
                           "child_cpu_s": round((r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime), 3)}
    return phys, timing
