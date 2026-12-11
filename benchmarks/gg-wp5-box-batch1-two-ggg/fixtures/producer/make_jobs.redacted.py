# redacted copy (sha256 of the original: 4d377fe2e6413001dd715a9fa8b011f8c969049d9059b6d8228e90093d91ccad); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""v5 job lists (glue): route-A graph runs at explicit (lambda, npts) of the v5 amendment, sign controls, Born calibration.

usage (repository root): python3 -B benchmarks/gg-wp5-box-v5/make_jobs.py KIND OUT.txt K HOST[,HOST...] EVENT[,EVENT...] [SPEC]
KIND routeA: SPEC = comma list of {c64, c80, alt64} (lambda_c / lambda_alt of the host class)
KIND sign  : orig/rev/perm at K, npts 24, lambda_c
KIND born  : one `checks` run (first host id) at all EVENTS, K 8, npts 8 (only its born block is used)
Existing output files (v5 or v4 routeA directory) are skipped (not listed)."""
import json, os, sys

V5 = "benchmarks/gg-wp5-box-v5"
BIN = "<private path>"
R = "<private path>"
SIGN = "benchmarks/gg-wp5-box-production/runs/sign/routes-%s.json.gz"
EV = {"archived": "benchmarks/qqbar-bridge-partners/fixtures/archived-point.json",
      "authors1tev": "benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json"}
plan = {h["name"]: h for h in json.load(open("benchmarks/gg-wp5-box-production/runs/plan-wp5.json"))["hosts"]}
kind, out, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
hosts, events = sys.argv[4].split(","), sys.argv[5].split(",")
spec = sys.argv[6].split(",") if len(sys.argv) > 6 else []


def lam(h):
    return (3, 2) if h["three_gluon_vertices"] == 1 else (5, 8)


lines = []
if kind == "born":
    h = plan[hosts[0]]
    evs = " ".join("--event %s=%s" % (e, EV[e]) for e in events)
    lab = "B-born-%s" % "-".join(events)
    lines.append((lab, "%s checks --routes %s --id %s %s --k 8 --npts 8 --hnpts 8 --lam 3 --out %s/runs/born/%s.json" % (BIN, R, h["id"], evs, V5, lab)))
for hn in hosts if kind != "born" else []:
    h = plan[hn]
    lc, la = lam(h)
    rel = "ghost=%s,gluon=%s" % (h["partners"]["ghost loop"]["id"], h["partners"]["gluon loop"]["id"])
    for ev in events:
        evarg = "%s=%s" % (ev, EV[ev])
        if kind == "routeA":
            for s in spec:
                l, n = {"c64": (lc, 64), "c80": (lc, 80), "alt64": (la, 64)}[s]
                lab = "A-%s-%s-l%d-n%d-k%d" % (hn, ev, l, n, K)
                if any(os.path.exists("%s/runs/routeA/%s.json" % (d, lab)) for d in (V5, V5.replace("v5", "v4"))):
                    continue
                lines.append((lab, "%s graph --routes %s --id %s --relation-ids %s --lo -4 --hi 0 --event %s --methods A-direct --k %d --rho 0.12 --npts %d --hnpts 64 --lam %d --out %s/runs/routeA/%s.json"
                              % (BIN, R, h["id"], rel, evarg, K, n, l, V5, lab)))
        elif kind == "sign":
            for var, routes in (("orig", R), ("rev", SIGN % "rev"), ("perm", SIGN % "perm")):
                lab = "S-%s-%s-%s" % (hn, ev, var)
                lines.append((lab, "%s graph --routes %s --id %s --relation-ids %s --lo -4 --hi 0 --event %s --methods A-direct --k %d --rho 0.12 --npts 24 --hnpts 24 --lam %d --out %s/runs/sign/%s.json"
                              % (BIN, routes, h["id"], rel, evarg, K, lc, V5, lab)))
with open(out, "x") as f:
    for lab, cmd in lines:
        f.write("%s\t%s\n" % (lab, cmd))
print(len(lines), "jobs ->", out)
