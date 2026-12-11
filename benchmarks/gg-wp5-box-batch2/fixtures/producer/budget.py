"""v5 CPU projection (glue): ledger total so far + estimated CPU of every job not yet done in the given job files
+ remaining pySecDec metric packages (400 CPU-s each, amendment) + EXTRA. Estimates per route-A job: mean ledger CPU
of finished runs of the same (class, npts, K) in the v5 or v4 ledgers; npts 80 without data = npts-64 mean x (80/64)^3;
sign controls = npts-64 K16 mean x (24/64)^3.

usage (repository root): python3 -B benchmarks/gg-wp5-box-v5/budget.py LIMIT_H EXTRA_S JOBFILE [JOBFILE ...]
exit 0 if the projection <= LIMIT_H CPU-h, 1 otherwise; prints the projection as JSON"""
import json, os, re, sys
sys.path.insert(0, "benchmarks/gg-wp5-box-v5")
import v5lib as L

V5L, V4L = "benchmarks/gg-wp5-box-v5/runs/cpu-ledger.jsonl", "benchmarks/gg-wp5-box-v4/runs/cpu-ledger.jsonl"
LOG = "benchmarks/gg-wp5-box-v5/runs/logs"
PSD = "benchmarks/gg-wp5-box-v5/runs/psd"
rx = re.compile(r"A-(D\d+)-\w+-l(\d+)-n(\d+)-k(\d+)$")


def rows(p):
    return [json.loads(l) for l in open(p)] if os.path.exists(p) else []


def cpu(r):
    return r["cpu_user_s"] + r["cpu_sys_s"]


v5 = rows(V5L)
done_s = sum(cpu(r) for r in v5)
stat = {}
for r in v5 + rows(V4L):
    m = rx.match(r["label"])
    if m and r.get("exit") == 0:
        stat.setdefault((L.cls(m.group(1)), int(m.group(3)), int(m.group(4))), []).append(cpu(r))
mean = {k: sum(v) / len(v) for k, v in stat.items()}


def est(lab):
    m = rx.match(lab)
    if m:
        c, n, K = L.cls(m.group(1)), int(m.group(3)), int(m.group(4))
        return mean.get((c, n, K), mean.get((c, 64, K), mean[(c, 64, 16)] * 1.6) * (n / 64) ** 3)
    if lab.startswith("S-"):
        return mean[(L.cls(lab.split("-")[1]), 64, 16)] * (24 / 64) ** 3
    return 60.0


limit, extra = float(sys.argv[1]), float(sys.argv[2])
todo = 0.0
for jf in sys.argv[3:]:
    for line in open(jf):
        lab = line.split("\t", 1)[0]
        if not os.path.exists("%s/%s.done" % (LOG, lab)):
            todo += est(lab)
psd_left = sum(1 for h in L.PLAN for ev in ("archived", "authors1tev") if not os.path.exists("%s/u5m%s-%s-e5.json" % (PSD, h, ev))) / 2
proj = done_s + todo + 400 * psd_left + extra
out = {"ledger_cpu_h": done_s / 3600, "queued_route_A_h": todo / 3600, "psd_metric_left_packages": psd_left, "extra_h": extra / 3600,
       "projected_h": proj / 3600, "limit_h": limit, "ok": proj / 3600 <= limit, "means_s": {"%s n%d K%d" % k: round(v) for k, v in mean.items()}}
print(json.dumps(out))
sys.exit(0 if out["ok"] else 1)
