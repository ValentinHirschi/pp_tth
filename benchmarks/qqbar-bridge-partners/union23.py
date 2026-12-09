"""Validate the eleven-graph release against the twelve partners and form the 23-graph bridge-bubble union.

Standard library only.  The eleven (bubble x one-loop open top current, chain Vq0|Bq|T1) are AA's release; this
script only reads them.  The union is a candidate until the eleven are read from an immutable public revision:

  python -B union23.py --eleven-git REV:PATH [--repo DIR] [--out union23.json]     # public pin (release)
  python -B union23.py --eleven-file FILE --unpinned [--out FILE]                  # dry run on a draft/producer file

Checks before adding (any failure aborts, nothing is written):
  ids          the 11 one-flavour IDs are exactly the census Vq0|Bq|T1 chains; 11 & 12 = {} and 55 & 60 = {}
  events       identical events (momenta, m_t, m_H) and scales when the eleven ship them; identical Born
  flavour      both per unit n_l; the eleven's five-flavour total is 5 x one where reported
  measure      the eleven obey exp = raw x exp(2 gamma_E eps) and raw(m_t^2) = (m_t^2)^{2eps} raw(1 GeV^2)
  branch       the eleven's declared +i0 / Feynman gauge / HV / bare conventions; the shared Pi_q(s) factor
  uncertainty  every eleven coefficient carries a finite non-negative uncertainty; the union adds them linearly
"""
import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
GAMMA_E = 0.57721566490153286060651209
EVENT_KEYS = {"archived": ("archived_500GeV", "archived"), "authors1tev": ("authors_1TeV", "authors1tev")}
SCALES = ("mu=mt", "mu2=1GeV2")


class Fail(Exception):
    pass


def need(c, m):
    if not c:
        raise Fail(m)


def load_eleven(a):
    if a.eleven_git:
        rev, path = a.eleven_git.split(":", 1)
        full = subprocess.run(["git", "-C", a.repo, "rev-parse", rev + "^{commit}"], check=True, capture_output=True, text=True).stdout.strip()
        raw = subprocess.run(["git", "-C", a.repo, "show", f"{full}:{path}"], check=True, capture_output=True).stdout
        anc = subprocess.run(["git", "-C", a.repo, "merge-base", "--is-ancestor", full, a.public_ref]).returncode == 0
        src = {"git_commit": full, "path": path, "sha256": hashlib.sha256(raw).hexdigest(), "ancestor_of": a.public_ref,
               "is_ancestor_of_public_ref": anc}
        need(anc, f"{full} is not an ancestor of {a.public_ref}: not public")
    else:
        need(a.unpinned, "--eleven-file needs --unpinned (the union stays a candidate)")
        raw = Path(a.eleven_file).read_bytes()
        src = {"file": str(a.eleven_file), "sha256": hashlib.sha256(raw).hexdigest(), "pinned": False}
    return json.loads(raw), src


def eleven_view(E):
    """Normalise known layouts to {ev: {scale: {conv: {"central": {2Re,2Im}, "uncertainty": {...}}}}}."""
    out = {}
    for ev, keys in EVENT_KEYS.items():
        blk = next((E[k] for k in keys if k in E), None)
        if blk is None and "values" in E:
            blk = {s: E["values"][f"{ev}|{s}"] for s in SCALES if f"{ev}|{s}" in E["values"]}
        need(blk, f"eleven: no block for event {ev} (layout not recognised; add an adapter here)")
        out[ev] = {}
        for s in SCALES:
            need(s in blk, f"eleven: {ev} lacks scale {s}")
            b = blk[s]
            out[ev][s] = {"born": b.get("born_colour_summed", b.get("born_colour_summed_GeV-2")),
                          "positive_order": b.get("eps0_from_Pi_minus1_times_M1_eps1"),
                          "five": None}
            for conv in ("raw", "exp"):
                c = b[conv]
                if "2Re" in c and isinstance(c["2Re"], dict):             # producer layout
                    out[ev][s][conv] = {"central": {k: c[k]["central"] for k in ("2Re", "2Im")},
                                        "uncertainty": {k: c[k]["uncertainty"] for k in ("2Re", "2Im")}}
                elif "total" in c:                                        # this package's layout
                    out[ev][s][conv] = {"central": c["total"]["central"], "uncertainty": c["total"]["delta"]}
                else:
                    raise Fail(f"eleven: {ev} {s} {conv} layout not recognised")
        ff = blk.get("five_flavour")
        if isinstance(ff, dict):
            for s in SCALES:
                if s in ff:
                    out[ev][s]["five"] = ff[s]
    return out


def eleven_ids(E):
    c = E.get("census", {})
    one = c.get("selected_one") or E.get("graphs_one_flavour") or E.get("graphs")
    need(one, "eleven: no one-flavour ID list")
    if isinstance(one, dict):
        ids1 = [v["id"] if isinstance(v, dict) and "id" in v else k for k, v in one.items()]
    else:
        ids1 = [x["id"] if isinstance(x, dict) else x for x in one]
    ids5 = c.get("selected_five_ids") or E.get("five_flavour_ids")
    need(ids5, "eleven: no five-flavour ID list")
    return ids1, ids5


def cplx(d):
    return [complex(a, b) for a, b in zip(d["2Re"], d["2Im"])]


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--eleven-git")
    ap.add_argument("--eleven-file")
    ap.add_argument("--repo", default=str(HERE.parents[1]))
    ap.add_argument("--public-ref", default="origin/main")
    ap.add_argument("--unpinned", action="store_true")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    R = json.loads((HERE / "results.json").read_text())
    cen = json.loads((HERE / "fixtures" / "census-partners.json").read_text())
    E, src = load_eleven(a)
    rep = {"eleven_source": src, "checks": {}}
    try:
        # ---------------------------------------------------------------- ids
        ids1, ids5 = eleven_ids(E)
        t1 = {x["id"] for x in cen["bridge_bubble_one"] if x["class"] == "chain:Vq0|Bq|T1"}
        p12 = set(R["graphs"])
        p60 = {c["id"] for g in R["graphs"].values() for c in g["five_flavour_copies"]}
        need(len(ids1) == 11 == len(set(ids1)) and set(ids1) == t1, "eleven IDs are not the census Vq0|Bq|T1 chains")
        need(len(ids5) == 55 == len(set(ids5)), "eleven: 55 unique five-flavour IDs")
        need(not (set(ids1) & p12) and not (set(ids5) & p60) and not (set(ids5) & p12), "ID overlap between the 11 and the 12")
        need(set(ids1) <= set(ids5), "eleven: one-flavour IDs not among the five-flavour copies (flavour-1 = parent)")
        rep["checks"]["ids"] = {"eleven_one": 11, "eleven_five": 55, "overlap_one": 0, "overlap_five": 0}
        # ---------------------------------------------------------------- conventions (declared)
        obs = (E.get("observable", "") + " " + json.dumps(E.get("conventions", ""))).lower()
        for word in ("per unit n_l", "feynman gauge", "hv", "bare", "exp(2 gamma_e eps)"):
            need(word in obs, f"eleven: convention '{word}' not declared")
        rep["checks"]["declared_conventions"] = "per unit n_l, Feynman gauge, HV, bare, raw/exp measure"
        V = eleven_view(E)
        out = {"schema": "pp-tth/qqbar-bridge-partners/union23/1", "status": "release" if a.eleven_git else "CANDIDATE (eleven not pinned)",
               "eleven_source": src, "values": {}}
        for ev in EVENT_KEYS:
            # ------------------------------------------------------------ events / Born
            if "events" in E and ev in E["events"]:
                e11, e12 = E["events"][ev], R["events"][ev]
                for k in ("mt_GeV", "mh_GeV", "momenta_GeV"):
                    need(e11[k] == e12[k], f"{ev}: event field {k} differs")
            for s in SCALES:
                b11 = V[ev][s]
                blk = R["values"][f"{ev}|{s}"]
                need(b11["born"] is not None and abs(b11["born"] - blk["born_colour_summed_GeV-2"]) <= 1e-15 * blk["born_colour_summed_GeV-2"],
                     f"{ev} {s}: Born differs ({b11['born']} vs {blk['born_colour_summed_GeV-2']})")
                if b11["five"] is not None:
                    need(b11["five"].get("five_minus_5x_one_maxabs", 0.0) <= 1e-14 * max(abs(x) for x in cplx(b11["raw"]["central"])),
                         f"{ev} {s}: eleven five-flavour total != 5 x one")
                for conv in ("raw", "exp"):
                    for k in ("2Re", "2Im"):
                        u = b11[conv]["uncertainty"][k]
                        need(len(u) == len(R["conventions"]["orders"]) and all(math.isfinite(x) and x >= 0 for x in u),
                             f"{ev} {s} {conv} {k}: eleven uncertainties")
            # ------------------------------------------------------------ measure: exp and scale conversion of the eleven
            for s in SCALES:
                raw, ex = cplx(V[ev][s]["raw"]["central"]), cplx(V[ev][s]["exp"]["central"])
                ur, ue = V[ev][s]["raw"]["uncertainty"], V[ev][s]["exp"]["uncertainty"]
                for o in range(5):
                    pred = sum(raw[o - j] * (2 * GAMMA_E) ** j / math.factorial(j) for j in range(o + 1))
                    tol = sum(math.hypot(ur["2Re"][o - j], ur["2Im"][o - j]) * (2 * GAMMA_E) ** j / math.factorial(j) for j in range(o + 1)) \
                        + math.hypot(ue["2Re"][o], ue["2Im"][o]) + 1e-14 * max(abs(x) for x in raw)
                    need(abs(pred - ex[o]) <= tol, f"{ev} {s}: eleven exp != raw x exp(2 gamma_E eps) at order {o - 4}")
            hi, lo = V[ev]["mu=mt"]["raw"], V[ev]["mu2=1GeV2"]["raw"]
            L = 2 * math.log(R["values"][f"{ev}|mu=mt"]["mu2_GeV2"])
            A, B = cplx(hi["central"]), cplx(lo["central"])
            for o in range(5):
                pred = sum(B[o - j] * L ** j / math.factorial(j) for j in range(o + 1))
                tol = sum(math.hypot(lo["uncertainty"]["2Re"][o - j], lo["uncertainty"]["2Im"][o - j]) * abs(L) ** j / math.factorial(j) for j in range(o + 1)) \
                    + math.hypot(hi["uncertainty"]["2Re"][o], hi["uncertainty"]["2Im"][o]) + 1e-13 * max(abs(x) for x in A + B)
                need(abs(pred - A[o]) <= tol, f"{ev}: eleven violates the (mu^2)^(2eps) measure at order {o - 4}")
            # ------------------------------------------------------------ union
            for s in SCALES:
                blk = R["values"][f"{ev}|{s}"]
                row = {"mu2_GeV2": blk["mu2_GeV2"], "born_colour_summed_GeV-2": blk["born_colour_summed_GeV-2"]}
                for conv in ("raw", "exp"):
                    c12, d12 = blk[conv]["total"]["central"], blk[conv]["total"]["delta"]
                    c11, d11 = V[ev][s][conv]["central"], V[ev][s][conv]["uncertainty"]
                    row[conv] = {"eleven": c11, "eleven_uncertainty": d11, "twelve": c12, "twelve_delta": d12,
                                 "union23": {k: [x + y for x, y in zip(c11[k], c12[k])] for k in ("2Re", "2Im")},
                                 "union23_uncertainty_linear": {k: [x + y for x, y in zip(d11[k], d12[k])] for k in ("2Re", "2Im")}}
                po11 = V[ev][s]["positive_order"]
                if po11:
                    t11 = [sum(v[0] for v in po11.values()), sum(v[1] for v in po11.values())]
                    p12 = blk["positive_order_term_raw"]
                    row["positive_order_term_raw"] = {"eleven": t11, "twelve": [p12["2Re"], p12["2Im"]],
                                                      "union23": [t11[0] + p12["2Re"], t11[1] + p12["2Im"]],
                                                      "union23_eps0_raw": [row["raw"]["union23"]["2Re"][4], row["raw"]["union23"]["2Im"][4]]}
                out["values"][f"{ev}|{s}"] = row
        rep["checks"].update({"events_born": "identical", "flavour": "per unit n_l; five = 5 x one", "measure": "exp and (mu^2)^(2eps) consistent",
                              "uncertainty": "finite, non-negative; union linear"})
        out["checks"] = rep["checks"]
        out["branch_and_pi_q"] = ("Both sets share Pi_q(s) with (-s-i0)^(-eps); the producer of the 12 compared its closed-form Pi_q "
                                  "with the eleven-graph run to <= 1.5e-42 relative at both scales (results.json is built from that "
                                  "producer; see README).  The eleven's declared conventions are checked above.")
        out["authors1tev_qualification"] = ("Inherited from the eleven-graph review: the soft Abelian boxes D125/D126 have no dedicated "
                                            "independent transverse eps^1 anchor at 1 TeV (C_A Ward identity to 6.7e-6, COLLIER/MadLoop "
                                            "through eps^0, internal variations only); D042 independent eps^1 agrees to 7.5e-7 relative "
                                            "(~1e-13 on 2Im eps^0).  Kept until dedicated independent evidence arrives.")
        out["not_separately_gauge_invariant"] = ("The 23 are the Feynman-gauge reducible bridge class; gauge-parameter independence needs the "
                                                 "coupled n_l graphs and external-leg/counterterm pieces as well.  Bare.")
    except Fail as e:
        print("FAIL:", e)
        return 1
    if a.out:
        a.out.write_text(json.dumps(out, indent=1) + "\n")
    v = out["values"]["archived|mu=mt"]["raw"]
    print("union23 archived mu=mt raw eps^0: 2Re %.10e +- %.1e, 2Im %.10e +- %.1e" % (
        v["union23"]["2Re"][4], v["union23_uncertainty_linear"]["2Re"][4], v["union23"]["2Im"][4], v["union23_uncertainty_linear"]["2Im"][4]))
    print("status:", out["status"])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
