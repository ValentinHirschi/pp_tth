"""Sector-215 upstream pipeline stages after the exact weights (see METHOD.md).

  outer   WORK BIN [JOBS]   sector215_outer for every column group of both flavours -> WORK/outer-*/r*/
  merge   WORK              one proper-label union for all columns -> WORK/merged/*.json, WORK/outer-labels.json
  sources WORK BIN [JOBS]   unchanged d0409_s95_input (e9 and e11 dot placements) -> WORK/dots/
  plan    WORK BIN MODE     MODE=tracked: authenticate and use fixtures/plan.json; MODE=fresh: rediscover
                            with the shared d0409_deep extended S95 seed ladder and require equality with the tracked plan
  fits    WORK BIN [JOBS]   unchanged d0409_deep fit for the 13 released columns -> WORK/fits/
  handoff WORK OUT.json.gz  the 13 exact ordinary + six-line coefficient columns for the downstream stage
  downstream WORK OUT.json  exact equality of the hand-off with the packet consumed by reduction/sector215_born
                            (read only; its three spin-fit columns carry other names, see DOWNSTREAM_NAMES)

BIN is the directory holding the release examples (CARGO_TARGET_DIR/release/examples).
"""

import gzip
import hashlib
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIX = HERE / "fixtures"
REC = ROOT / "reduction/fixtures/two-loop-d0409-paper95-archived-recurrence.json.gz"
ZERO = {"numerator": [], "denominator": ["1"], "pole_order": 0}
HEL = [f"total:{h}" for h in range(16)]
GROUPS = {
    "n_l1": ["total:16,induced:16", "total:17,total:18,total:19", *(",".join(HEL[i:i + 4]) for i in range(0, 16, 4))],
    "n_l0": ["total:16,induced:16", "total:17,total:18,total:19", *(",".join(HEL[i:i + 4]) for i in range(0, 16, 4)),
             "total:20,induced:19,induced:20"],
}
# The 13 released (fitted) columns: name -> (flavour tag, class, index, description)
RELEASED = {
    "n_l1-total-16": "D0937+D0939 Born route A, native + from-223",
    "n_l1-induced-16": "D0937+D0939 Born route A, from-223 class",
    "n_l1-total-17": "D0937 helicity 11 alone (unprojected H11 anchor column)",
    "n_l1-total-18": "D0939 helicity 11 alone (unprojected H11 anchor column)",
    "n_l1-total-19": "Born route A of D0939-D0937 (orientation control)",
    "n_l0-total-16": "D0496 Born route A, native + from-223",
    "n_l0-induced-16": "D0496 Born route A, from-223 class",
    "n_l0-total-17": "D0496 route C (Cartesian-level projection, one conversion)",
    "n_l0-total-18": "D0496 colour components that vanish exactly (fit-noise control)",
    "n_l0-total-19": "D0496 packed Cartesian spin-fit shift after native conversion (exact intercept 2c' and separately converted slope), native + from-223",
    "n_l0-induced-19": "D0496 packed spin-fit shift, from-223 class",
    "n_l0-total-20": "D0496 c' (exact half of the packed eps^0 part), native + from-223",
    "n_l0-induced-20": "D0496 c', from-223 class",
}


# reduction/sector215_born names of the three additional spin-fit columns
DOWNSTREAM_NAMES = {"n_l0-total-20": "cprime-total", "n_l0-induced-20": "cprime-induced", "n_l0-induced-19": "col18-induced"}
DOWNSTREAM = ROOT / "reduction/sector215_born/coefficients.json.gz"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def strip_times(v):
    if isinstance(v, dict):
        return {k: strip_times(x) for k, x in v.items() if not any(t in k for t in ("second", "time", "elapsed"))}
    return [strip_times(x) for x in v] if isinstance(v, list) else v


def plan_digest(path):
    """SHA-256 of the plan content without wall times (a fresh rediscovery differs only in its 'seconds')."""
    return hashlib.sha256(json.dumps(strip_times(json.loads(Path(path).read_text())), sort_keys=True).encode()).hexdigest()


def run(cmd, log=None, env=None):
    with open(log, "w") if log else open("/dev/null", "w") as out:
        subprocess.run([str(c) for c in cmd], check=True, cwd=ROOT, stdout=out, stderr=subprocess.STDOUT if log else None, env=env)


def outer(work, bins, jobs=6):
    work, bins = Path(work), Path(bins)
    tasks = []
    for tag, groups in GROUPS.items():
        for i, cols in enumerate(groups):
            d = work / f"outer-{tag}" / f"r{i}"
            d.mkdir(parents=True)
            tasks.append((tag, d, cols))
    t = {}

    def one(task):
        tag, d, cols = task
        t0 = time.time()
        run([bins / "sector215_outer", work / f"weights-{tag}.json", REC, d, cols], log=d / "stdout.json")
        return f"{tag}/{d.name}", time.time() - t0
    with ThreadPoolExecutor(int(jobs)) as ex:
        for k, s in ex.map(one, tasks):
            t[k] = round(s, 3)
    reports = [json.loads((d / "outer-report.json").read_text()) for _, d, _ in tasks]
    structural = {json.dumps(r["structural_proper_labels"]) for r in reports}
    if len(structural) != 1:
        raise SystemExit("structural proper outer labels differ between runs")
    (work / "outer-seconds.json").write_text(json.dumps(t, indent=1) + "\n")


def pad_proper(doc, union):
    by_word = {tuple(t["powers"]): t["coefficient"] for t in doc["proper_terms"]}
    if len(by_word) != len(doc["proper_terms"]) or not set(by_word).issubset(union):
        raise ValueError("Duplicate or unexpected proper label")
    doc["proper_terms"] = [{"powers": list(n), "coefficient": by_word.get(n, [ZERO, ZERO])} for n in union]
    doc["proper_union_size"] = len(union)


def merge(work):
    work = Path(work)
    out = work / "merged"
    out.mkdir()
    files = [f for tag in GROUPS for f in sorted((work / f"outer-{tag}").glob("r*/canonical-*.json"))]
    docs = {f: json.loads(f.read_text()) for f in files}
    labels = {(tag, cls, int(index)) for tag, groups in GROUPS.items()
              for group in groups for cls, index in (item.split(":") for item in group.split(","))}
    have = [(f.parent.parent.name.removeprefix("outer-"), d["class"], d["column_index"]) for f, d in docs.items()]
    if len(have) != len(labels) or set(have) != labels:
        raise ValueError("Missing or duplicate outer coefficient column")
    union = sorted({tuple(t["powers"]) for d in docs.values() for t in d["proper_terms"]
                    if any(c["numerator"] for c in t["coefficient"])})
    if len({tuple(d["event"]) for d in docs.values()}) != 1:
        raise SystemExit("columns from different events")
    report = json.loads((work / "outer-n_l1/r0/outer-report.json").read_text())
    structural = sorted(map(tuple, report["structural_proper_labels"]))
    if report["structural_proper_labels_nonzero_at_archived_event"] != len(set(structural)) or len(set(structural)) != len(structural):
        raise SystemExit("structural label count mismatch")
    if not set(union) <= set(structural):
        raise SystemExit("a weighted proper label is not a structural label")
    names = {}
    for f, d in docs.items():
        pad_proper(d, union)
        name = f"{f.parent.parent.name.removeprefix('outer-')}-{d['class']}-{d['column_index']}.json"
        raw = (json.dumps(d, separators=(",", ":")) + "\n").encode()
        (out / name).write_bytes(raw)
        names[name] = hashlib.sha256(raw).hexdigest()
    zero = sorted(set(structural) - set(union))
    doc = {"structural_proper_outer_labels": len(structural),
           "weighted_proper_outer_labels_union_all_columns": len(union),
           "proper_outer_labels_zero_in_every_column": len(zero),
           "columns_in_union": len(docs),
           "zero_labels": [list(z) for z in zero],
           "union_sha256": hashlib.sha256(json.dumps([list(u) for u in union]).encode()).hexdigest(),
           "structural_sha256": hashlib.sha256(json.dumps([list(u) for u in structural]).encode()).hexdigest(),
           "merged_sha256": dict(sorted(names.items())),
           "outer_report": {k: v for k, v in report.items() if k not in ("structural_proper_labels", "seconds")}}
    (work / "outer-labels.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: v for k, v in doc.items() if k not in ("zero_labels", "merged_sha256", "outer_report")}))


def sources(work, bins, jobs=6):
    work, bins = Path(work), Path(bins)
    (work / "dots").mkdir()
    names = sorted(p.stem for p in (work / "merged").glob("*.json"))

    def one(n):
        run([bins / "d0409_s95_input", work / f"merged/{n}.json", work / f"dots/{n}-dot9.json", work / f"dots/{n}-dot11.json"])
    with ThreadPoolExecutor(int(jobs)) as ex:
        list(ex.map(one, names))


def plan(work, bins, mode):
    work, bins = Path(work), Path(bins)
    (work / "plan").mkdir()
    pinned = json.loads((FIX / "manifest.json").read_text())["plan"]
    tracked = FIX / "plan.json"
    if sha(tracked) != pinned["sha256"]:
        raise SystemExit("tracked plan fails its pinned SHA-256")
    p = json.loads(tracked.read_text())
    dot = json.loads((work / "dots/n_l1-total-16-dot9.json").read_text())
    if p["event"] != dot["event"]:
        raise SystemExit("tracked plan belongs to another event")
    if mode == "fresh":
        run([bins / "d0409_deep", "s95-extended-plan", work / "dots/n_l1-total-16-dot9.json", 1000000007, "3/17", 16000000,
             work / "plan/plan.json"], log=work / "plan/plan.log")
        if plan_digest(work / "plan/plan.json") != plan_digest(tracked):
            raise SystemExit("fresh plan differs from the tracked plan")
    elif mode == "tracked":
        (work / "plan/plan.json").write_bytes(tracked.read_bytes())
    else:
        raise SystemExit("plan mode is tracked or fresh")


def fits(work, bins, jobs=4):
    work, bins = Path(work), Path(bins)
    out = work / "fits"
    out.mkdir()

    def one(c):
        t0 = time.time()
        run([bins / "d0409_deep", "fit", work / f"dots/{c}-dot9.json", work / "plan/plan.json", 768, out / f"{c}-fit.json"],
            log=out / f"{c}-fit.log")
        return c, round(time.time() - t0, 3)
    with ThreadPoolExecutor(int(jobs)) as ex:
        t = dict(ex.map(one, RELEASED))
    (work / "fit-seconds.json").write_text(json.dumps(t, indent=1) + "\n")


def handoff(work, dest):
    work = Path(work)
    cols = {}
    for c, desc in RELEASED.items():
        fit = json.loads((work / f"fits/{c}-fit.json").read_text())
        m = json.loads((work / f"merged/{c}.json").read_text())
        tag, cls, idx = c.split("-")
        if (m["class"], m["column_index"]) != (cls, int(idx)):
            raise SystemExit(f"column bookkeeping broken for {c}")
        cols[c] = {
            "flavour": m["flavour"], "class": cls, "column_index": int(idx), "column_name": m["column_name"],
            "description": desc,
            "six_line": m["canonical_terms"],
            "ordinary": {"schema": fit["schema"], "raw_labels": fit["raw_labels"], "terms": fit["terms"],
                         "CRT_bits": fit["CRT_bits"], "primes": len(fit["primes"]),
                         "training_regulators": fit["training_regulators"],
                         "off_training_regulators": fit["off_training_regulators"],
                         "complete_S95_proper": fit["complete_S95_proper"]},
            "merged_sha256": sha(work / f"merged/{c}.json"),
            "dot9_sha256": sha(work / f"dots/{c}-dot9.json"),
        }
    doc = {"schema": "pp-tth.sector215-upstream-coefficients.v1",
           "event": json.loads((work / "merged/n_l1-total-16.json").read_text())["event"],
           "variable": "epsilon", "d": "4-2*epsilon",
           "content": ("Exact Q(eps) coefficients of native mask 215 (paper T1 sector 95), all 16 helicities, "
                       "Born-projected: 'six_line' = coefficients of T1[78] (divided by sqrtC2) and T1[79] "
                       "(divided by sqrtD5) as in pp-tth.d0409.e12-paper95.v1; 'ordinary' = d0409_deep fit of every "
                       "proper outer integral onto the 17 lower T1 directions (raw_labels, real/imaginary parts). "
                       "Physical contraction, phase, Born normalisation and cumulatives are downstream."),
           "spin_fit_variations_from_columns": {
               "full c(eps+1)(eps+2)": "col19 + eps^2 * col20",
               "linear part (as packed)": "col19",
               "quadratic part": "eps^2 * col20",
               "alternative L(6,7)-L(6,8) = c(1+eps)/2": "(1+eps)/2 * col20",
               "alternative L(7,8)-L(6,8) = -c(1+eps/2)": "-(1+eps/2) * col20",
               "classes": "total and induced (from-223) are released; native-direct = total - induced"},
           "plan_content_sha256": plan_digest(work / "plan/plan.json"),
           "columns": cols}
    raw = (json.dumps(doc, separators=(",", ":"), sort_keys=True) + "\n").encode()
    with open(dest, "wb") as f:
        with gzip.GzipFile(fileobj=f, mode="wb", compresslevel=9, mtime=0, filename="") as g:
            g.write(raw)
    print(json.dumps({"columns": len(cols), "logical_sha256": hashlib.sha256(raw).hexdigest(), "gzip_sha256": sha(dest)}))


def read_packet(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw)


def coefficient_packet(upstream, reference):
    """Adapt all recalculated rationals; keep only the published numerical controls."""
    from fractions import Fraction

    if (upstream["schema"] != "pp-tth.sector215-upstream-coefficients.v1"
            or reference["schema"] != "pp-tth-mask215-signed-coefficients-v1"
            or reference["event"] != upstream["event"]):
        raise ValueError("Incompatible coefficient schemas or event")
    if set(upstream["columns"]) != set(RELEASED):
        raise ValueError("Incorrect upstream column set")
    if set(reference["columns"]) != {DOWNSTREAM_NAMES.get(key, key) for key in RELEASED}:
        raise ValueError("Incorrect downstream column set")
    p = reference["fresh_prime"]
    epsilon = Fraction(reference["fresh_epsilon"])
    x = epsilon.numerator * pow(epsilon.denominator, -1, p) % p

    def at(poly):
        total = 0
        for value in reversed(poly):
            value = Fraction(value)
            total = (total * x + value.numerator * pow(value.denominator, -1, p)) % p
        return total

    packet = {k: v for k, v in reference.items() if k != "columns"}
    packet["columns"] = {}
    report = {"columns": {}}
    for key, col in upstream["columns"].items():
        name = DOWNSTREAM_NAMES.get(key, key)
        expected = reference["columns"][name]
        tag, cls, index = key.split("-")
        if (col["flavour"], col["class"], col["column_index"]) != (tag.replace("l", "l^"), cls, int(index)):
            raise ValueError(f"Incorrect upstream column identity for {key}")
        names = col["ordinary"]["raw_labels"]
        if len(names) != 17 or len(set(names)) != 17 or names != reference["ordinary_directions"]:
            raise ValueError(f"Incorrect ordinary direction order for {key}")
        terms = col["ordinary"]["terms"]
        components = ("real", "imaginary")
        by_direction = {(t["raw_master"], t["component"]): [t["numerator"], t["denominator"]] for t in terms}
        if len(terms) != 34 or set(by_direction) != {(n, j) for n in names for j in components}:
            raise ValueError(f"Missing or duplicate ordinary components for {key}")
        lower = [[by_direction[n, j] for j in components] for n in names]
        rows = col["six_line"]
        if (len(rows) != 2 or {r["T1_row"]: r["divide_by"] for r in rows} != {78: "sqrtC2", 79: "sqrtD5"}
                or any(len(r["coefficient"]) != 2 for r in rows)):
            raise ValueError(f"Incorrect six-line rows, components or root divisors for {key}")
        six = {str(r["T1_row"]): [r["divide_by"], [[v["numerator"], v["denominator"]] for v in r["coefficient"]]]
               for r in rows}
        probe = [at(a) * pow(at(b), -1, p) % p for row in lower for a, b in row]
        ok = {"ordinary_equal": lower == expected["ordinary"], "six_line_equal": six == expected["six_line"],
              "their_held_out_probe_equals_exact_fit": probe == [v % p for v in expected["fresh_field"]]}
        if not all(ok.values()):
            raise ValueError(f"Coefficient comparison failed for {key}: {ok}")
        packet["columns"][name] = {"ordinary": lower, "six_line": six, "fresh_field": expected["fresh_field"],
                                   "amplitude_check": expected["amplitude_check"]}
        report["columns"][key] = {"downstream_name": name, **ok}
    if packet != reference:
        raise ValueError("Adapted logical packet differs from the signed reference")
    return packet, report


def downstream(source, dest):
    """Write the signed input and pass it to sector215_born's normal entry."""
    source, dest = Path(source), Path(dest)
    if source.is_dir():
        source = source / "coefficients.json.gz"
    packet, report = coefficient_packet(read_packet(source), read_packet(DOWNSTREAM))
    raw = (json.dumps(packet, sort_keys=True, separators=(",", ":")) + "\n").encode()
    target = dest.parent / "sector215-born-input.json.gz"
    with target.open("wb") as f:
        with gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=1, mtime=0) as stream:
            stream.write(raw)
    signed = dest.parent / "sector215-born.json"
    born = DOWNSTREAM.parent
    with signed.open("w") as f:
        subprocess.run([sys.executable, "-B", "-I", str(born / "replay.py"), "--coefficients", str(target.resolve()),
                        "--support"], check=True, cwd=ROOT, stdout=f)
    if json.loads(signed.read_bytes()) != json.loads((born / "born.json").read_bytes()):
        raise ValueError("Reassembled signed result differs from the published Born result")
    result = json.loads(signed.read_bytes())
    report.update({"downstream_packet_sha256": sha(DOWNSTREAM), "signed_packet_canonical_json_sha256": hashlib.sha256(raw).hexdigest(),
                   "signed_packet_logically_equals_published": True, "generated_gzip_matches_published_bytes": sha(target) == sha(DOWNSTREAM),
                   "ordinary_rational_components": 13 * 34, "six_line_rational_components": 13 * 4,
                   "signed_output_sha256": sha(signed), "signed_output_equals_published": True,
                   "held_out_modular_components": result["checked_modular_coefficients"],
                   "signed_real_amplitude_components": result["checked_real_amplitude_components"]})
    dest.write_text(json.dumps(report, indent=1) + "\n")
    print(f"All {len(report['columns'])} recalculated columns reproduce the signed Born result")


if __name__ == "__main__":
    stage, *args = sys.argv[1:]
    {"outer": outer, "merge": merge, "sources": sources, "plan": plan, "fits": fits, "handoff": handoff, "downstream": downstream}[stage](*args)
