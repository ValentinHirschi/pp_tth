"""λ-variation control for single-route hosts (verifier): graph values of λ=4 at high resolution and λ=12 nominal
against the λ=8 nominal and high-resolution runs; max over bubbles, charts, parts, orders of |x-y|/max(|x|,|y|) per
(chart, part), and the same restricted to the mu2=1 charts and to the metric part.
usage (repository root): python3 -B benchmarks/gg-wp4-crossline-production/lam_compare.py HOST [HOST...]"""
import json, os, sys
R = "benchmarks/gg-wp4-crossline-production/runs/"


def cv(p):
    return [complex(a, b) for a, b in zip(p["two_re"], p["two_im"])]


def d(va, vb, charts=None, parts=("graph", "metric", "longitudinal")):
    w = 0.0
    for b in va:
        for ch in va[b]:
            if charts and not any(c in ch for c in charts):
                continue
            for p in parts:
                x, y = cv(va[b][ch][p]), cv(vb[b][ch][p])
                m = max(max(map(abs, x)), max(map(abs, y)))
                if m > 0:
                    w = max(w, max(abs(i - j) for i, j in zip(x, y)) / m)
    return w


out = {}
for h in sys.argv[1:]:
    runs = {t: json.load(open(R + "%s-%s.json" % (h, t))) for t in ("nominal", "highres", "lam4", "lam4-highres", "lam12") if os.path.exists(R + "%s-%s.json" % (h, t))}
    for ev in ("archived", "authors1tev"):
        for m in ("A-reduced", "A-direct"):
            ref = runs["highres"][ev]["methods"][m]["values"]
            for t in runs:
                if t == "highres" or m not in runs[t][ev]["methods"]:
                    continue
                v = runs[t][ev]["methods"][m]["values"]
                out["%s|%s|%s|%s vs lam8-highres" % (h, ev, m, t)] = {"all": d(v, ref), "mu2=1 charts": d(v, ref, ("mu2=1",)), "metric part": d(v, ref, parts=("metric",))}
for k, v in out.items():
    print(k, " ".join("%s %.1e" % (a, b) for a, b in v.items()))
